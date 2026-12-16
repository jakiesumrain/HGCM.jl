# Joint flash-profile fitting

HGCM estimates several flash centers in one connected group by fitting shifted copies of a measured flash profile.
Each copy has its own position and amplitude. The fitted copies share one residual image.

The default `:profile` mode finds candidates on the residual image and refines them one at a time.
Select `:joint_profile` to start from a full gradient scan and fit all candidates with a shared background.
Either mode can run a separate one-versus-two test on the fitted spots.

Use the [eight-pixel example](undergraduate-guide.html#joint) to calculate one sweep by hand.
The [solver diagrams](undergraduate-guide.html#jointSolvers) show how the shared background connects distant flashes.
The [Xe model experiment](model-experiment.html#results) compares fitted positions with known impacts.

## Select the groups to fit

Supply one frame indexed as `image[x, y]` with one-based coordinates.
Let $I_p$ be the intensity of pixel $p=(x,y)$, $B$ the scalar `background`, and $t$ the `threshold`.
A pixel enters the connected-component search when

$$
I_p > B+t.
$$

Pixels that touch along an edge or a corner can belong to the same group.
Let $G$ denote a group and $n_G=|G|$ its area in pixels.

| Condition | Result |
| --- | --- |
| $n_G < \texttt{min\_area}$ | HGCM discards the group. |
| $\texttt{min\_area} \le n_G < \texttt{overlap\_area}$ | HGCM returns one intensity-weighted centroid. |
| $n_G \ge \texttt{overlap\_area}$ and `overlap_method=:profile` | HGCM fits residual peaks with the supplied `FlashFit`. The group can yield zero or more centers. |
| $n_G \ge \texttt{overlap\_area}$ and `overlap_method=:joint_profile` | HGCM seeds a shared profile fit with the gradient scan. The group can yield zero or more centers. |
| $n_G \ge \texttt{overlap\_area}$ and `overlap_method=:gradient` | HGCM uses its gradient method. |

The default overlap method is `:profile`.
Both profile modes require a `FlashFit` when `overlap_area` is at most the frame's pixel count.
HGCM checks this requirement before it alters the output vector or calls the callback.
Set `overlap_area=length(frame) + 1` to use intensity-weighted centroids for all retained groups.

For the intensity-weighted centroid, define $w_p=I_p-B$. Then

$$
{\hat{\boldsymbol c}}=\frac{\sum_{p\in G} w_p\,p}{\sum_{p\in G} w_p}.
$$

The group area controls which algorithm runs. HGCM applies the same rule to isolated flashes and overlapping flashes.
See `append_traced!` in [the centroiding code](../src/HGCM.jl).

## Prepare the flash profile

Use `FlashFit(profile; min_amplitude)` to prepare the template with the default fitting options.
Supply an odd-sized, finite, nonnegative matrix in `profile[x, y]` order.
Each dimension must contain at least three pixels. Put the reference center on the middle pixel.
HGCM requires at least one positive profile value.

To measure a profile, select isolated flashes recorded at the same detector settings.
Subtract the local background from each flash patch. Align each patch at subpixel precision.
Normalize the patches before you combine them. Use enough pixels to include the flash tails.
[Calibration procedure and worked example](flash-fit-calibration.md)

HGCM divides the supplied profile $P$ by its maximum.

$$
T_{ij}=\frac{P_{ij}}{\max_{u,v} P_{uv}}.
$$

The amplitude multiplies this unit-peak profile. Consequently the amplitude has the intensity units of the frame.
It estimates the peak of the normalized profile before interpolation. An interpolated kernel can have a sampled maximum below one.

### Choose the subpixel grid

Let $N$ be `subpixels`, the number of subdivisions per detector pixel on each axis.
The implementation stores a position as an integer $q$ in units of $1/N$ pixel.
Set $s=\lfloor N/2\rfloor$. Define the integer anchor $a$, the phase index $h$, and the offset $\delta$.

$$
a(q)=\left\lfloor\frac{q+s}{N}\right\rfloor,\qquad
h(q)=1+\operatorname{mod}(q+s,N),\qquad
\delta(q)=\frac{q}{N}-a(q)=\frac{h(q)-1-s}{N}.
$$

Each axis has $N$ offsets. HGCM precomputes $N^2$ pairs of offsets when it constructs `FlashFit`.
With the default $N=4$, the offsets are $\{-\tfrac12,-\tfrac14,0,\tfrac14\}$.
On this grid, $q=171$ represents $42.75$ pixels. Its anchor is $43$ and its offset is $-0.25$ pixels.
With $N=8$, HGCM prepares 64 kernels at eighth-pixel spacing.

For an offset $(\delta_x,\delta_y)$ and integer displacement $(d_x,d_y)$ from the anchor, sample $T$ at

$$
(u,v)=(d_x-\delta_x,\ d_y-\delta_y).
$$

Here $T$ uses coordinates relative to its middle pixel.
Let $i=\lfloor u\rfloor$, $j=\lfloor v\rfloor$, $\lambda=u-i$, and $\mu=v-j$.
The shifted kernel value is the bilinear interpolation

$$
\begin{aligned}
K(d_x,d_y)={}&(1-\lambda)(1-\mu)T_{i,j}
+\lambda(1-\mu)T_{i+1,j}\\
&+(1-\lambda)\mu T_{i,j+1}
+\lambda\mu T_{i+1,j+1}.
\end{aligned}
$$

The implementation uses zero outside the profile matrix.
For a profile of size $w\times h$, each shifted kernel has size $(w+2)\times(h+2)$.
The extra row and column on each side contain the possible interpolation beyond the original profile.
See `shifted_profile`, `anchor`, and `phase` in [the fitting code](../src/flash_fit.jl).

## Form the residual image

For each eligible group, HGCM starts with its pixel bounding box.
It extends the box by half the kernel size plus two pixels on each side.
It clips this box to the detector limits. The fit can use pixels below the threshold inside this box.

Let $W$ denote the resulting rectangle for group $G$.
By default, HGCM masks above-threshold pixels outside $G$ and all saturated pixels.
The initial residual in $W$ is

$$
R_p =
\begin{cases}
\mathrm{NaN} & I_p \ge \texttt{saturation},\\
\mathrm{NaN} & p\notin G \text{ and } I_p>B+t,\\
I_p-B & \text{otherwise}.
\end{cases}
$$

For a dark map, use the local background $B_p$ in place of $B$. A faint tail from another flash can still contribute at or below the threshold.
HGCM stores a masked pixel as `NaN` and excludes nonfinite residual values from least squares.
The workspace reuses the residual, anchor grid, and candidate buffers across groups and frames.
HGCM uses only the active rectangle of each image buffer.

Let $\mathcal A$ be the set of accepted flashes in this group.
Each flash $j$ has amplitude $a_j$ and center $\boldsymbol c_j$.
Write $K_j(p)$ for its shifted kernel at pixel $p$, with value zero outside its kernel window.
On the usable pixels, the residual is

$$
R_p = I_p-B-\sum_{j\in\mathcal A} a_j K_j(p).
$$

The group has its own residual image. HGCM fits different connected groups independently.
The residual includes the effect of every accepted flash in this group whose kernel covers pixel $p$.

## Derive the fit for one trial position

A trial position fixes the shifted kernel and the window. HGCM clips the window to $W$.
Let $\Omega$ be the finite pixels in the clipped window. If the window is clipped or masked, the fit requires at least three usable pixels and at least half of the clipped window, rounded up.
Use $z_p=R_p$ for each residual value and $k_p=K(p)$ for the trial kernel value.

HGCM fits an amplitude $a$ and a local constant background $b$ by unweighted least squares.

$$
J(a,b)=\sum_{p\in\Omega}(z_p-b-a k_p)^2.
$$

The constant $b$ absorbs a local offset relative to the residual. The fit estimates a new $b$ for each window.
First solve for the best $b$ at a fixed $a$. Let $n=|\Omega|$, $\bar z=\sum z_p/n$, and $\bar k=\sum k_p/n$.

$$
\frac{\partial J}{\partial b}=-2\sum_{p\in\Omega}(z_p-b-a k_p)=0
\quad\Longrightarrow\quad
b^{\star}(a)=\bar z-a\bar k.
$$

Substitute $b^{\star}(a)$ into $J$. Write $z_p'=z_p-\bar z$ and $k_p'=k_p-\bar k$.

$$
\begin{aligned}
J(a,b^{\star}(a))
&=\sum_{p\in\Omega}(z_p'-a k_p')^2\\
&=J_0-2aC+a^2 V,\\
J_0&=\sum_{p\in\Omega}(z_p')^2,\\
C&=\sum_{p\in\Omega} k_p' z_p',\\
V&=\sum_{p\in\Omega}(k_p')^2.
\end{aligned}
$$

When $V>0$, the derivative with respect to $a$ gives the least-squares amplitude.

$$
-2C+2aV=0
\quad\Longrightarrow\quad
a^{\star}=\frac{C}{V}.
$$

HGCM accumulates four sums over the same usable pixels. It obtains $C$ and $V$ without constructing centered arrays.

$$
\begin{aligned}
S_k&=\sum k_p, & S_{kk}&=\sum k_p^2,\\
S_z&=\sum z_p, & S_{kz}&=\sum k_p z_p,\\
V&=S_{kk}-\frac{S_k^2}{n},&
C&=S_{kz}-\frac{S_k S_z}{n}.
\end{aligned}
$$

The implementation requires $V>\operatorname{eps}(\texttt{Float64})$.
A constant kernel over the usable pixels gives $V=0$. In that case the local background can absorb the entire kernel.
HGCM uses positive amplitude estimates to search for the best center.
After the search, it accepts that center only when $a^{\star}\ge \texttt{min\_amplitude}$.

For a window with all pixels usable, HGCM stores $S_k$ and $V$ for each of the $N^2$ kernel phases.
Each trial then accumulates only $S_z$ and $S_{kz}$ in the original pixel order.
For clipped windows or nonfinite residual values, HGCM computes all four sums on the usable pixels.

The fit gain is the decrease in squared error within the window relative to a constant-only fit.

$$
\begin{aligned}
g&=J_0-J(a^{\star},b^{\star}(a^{\star}))\\
 &=2a^{\star}C-(a^{\star})^2V\\
 &=\frac{C^2}{V}=(a^{\star})^2V.
\end{aligned}
$$

HGCM rejects a negative correlation even though $C^2/V$ is positive.
Gain has units of intensity squared. The program accumulates the sums in `fit_flash_at`. [Julia implementation](../src/flash_fit.jl)

For a positive fit, the amplitude cutoff is equivalent to the local gain cutoff

$$
g\ge \texttt{min\_amplitude}^{\,2}\,V.
$$

The kernel phase and pixel mask can change $V$ between trial positions.
For a fixed trial with independent noise of common variance $\sigma^2$, the amplitude variance is

$$
\operatorname{Var}(a^\star)=
\frac{\operatorname{Var}(\sum_{p\in\Omega} k_p' z_p)}{V^2}
=\frac{\sigma^2\sum_{p\in\Omega}(k_p')^2}{V^2}
=\frac{\sigma^2}{V}.
$$

This noise result assumes a fixed window and a fixed trial position.
HGCM uses a fixed amplitude cutoff in intensity units. Use known overlaps and representative backgrounds to set the cutoff.

### Numerical example

Suppose the usable values are $k=(0,1,0,1)$ and $z=(10,50,10,50)$.
Then $\bar k=0.5$, $\bar z=30$, $V=1$, and $C=40$.
The fitted amplitude is $40$ and the fitted background is $10$. The fit gain is $1600$.

If this is the best position after the search, an amplitude cutoff of $35$ accepts it and a cutoff of $50$ rejects it.
Adding a uniform offset to all four data values changes $b^{\star}$ by the same offset. It leaves $a^{\star}$ and $g$ unchanged.

## Find and refine the flash positions

In `:profile` mode, HGCM searches the current residual at the start of each pass.

### Find new candidates

HGCM scans the original above-threshold pixels in the group on each pass.
An unmasked seed is an integer pixel with a residual maximum on both the horizontal and vertical axes.
For either axis, the center must equal or exceed both immediate neighbors and exceed at least one.
The peak check treats missing and masked neighbors as lower than any finite pixel.
On the first pass, the center of each connected saturated region can seed a fit based on the visible wings.
HGCM tries those centers before the unmasked peaks.

HGCM computes the fit gain and amplitude at each unmasked seed. It keeps
seeds with positive gain. With `early_seed_cutoff=true`, the default, it also
requires the seed amplitude to meet `min_amplitude` before refining the center.
Set `early_seed_cutoff=false` to apply the amplitude cutoff after refinement.
The fit applies the cutoff after refinement for seeds from saturated regions
in either mode.

HGCM sorts seeds by decreasing gain. Equal gains use row order, then column order.
HGCM checks each unmasked seed again against the current residual.
An earlier subtraction can remove the peak or reduce its gain.

### Refine a position

HGCM evaluates the seed position first. It then evaluates axial and diagonal offsets with
step size $s_0=\lfloor N/2\rfloor$ in grid units. It reduces the step to
$s_{i+1}=\lfloor s_i/2\rfloor$ after each round and stops when the step reaches zero.
For each step, it keeps the position with the highest valid gain.
The default grid uses a half-pixel step and then a quarter-pixel step.
At each step, HGCM tests the four axial offsets and then the four diagonal offsets.

A candidate replaces the previous best only when its gain is strictly larger.
Each trial requires a positive amplitude and enough usable pixels.
The best trial must clear `min_amplitude` before HGCM keeps it.

The fitted center must also meet two separation requirements.

1. Its integer anchor must be empty.
2. Its distance from every other accepted center must be at least `min_separation`.

HGCM checks the second condition with squared distances in grid units.

$$
(q_x-q_{x,j})^2+(q_y-q_{y,j})^2\ \ge\ (N\,\texttt{min\_separation})^2.
$$

HGCM uses an integer grid that stores the accepted flash at each occupied anchor.
The grid limits the distance checks to nearby anchors.
Each accepted flash adds its center to the grid and subtracts $aK$ from the residual.
See `refine_flash`, `is_separated`, and `update_residual!`. [Julia implementation](../src/flash_fit.jl)

## Why the fit is joint

Both methods share a residual. This section describes how the default `:profile` method refits accepted flashes.
The [full gradient scan](#fit-candidates-from-the-full-gradient-scan) starts the separate `:joint_profile` method.

Overlapping flashes contribute to the same pixels. The residual carries the current contributions of all accepted flashes.
For any accepted flash $j$, HGCM adds back that flash's current contribution before it refits $j$.

$$
z_p^{(j)}=R_p+a_jK_j(p)
=I_p-B-\sum_{\ell\in\mathcal A,\ \ell\ne j}a_\ell K_\ell(p).
$$

HGCM estimates the new position and amplitude using $z_p^{(j)}$.
It then subtracts the new contribution from this residual.

$$
R_p^{\text{new}}=z_p^{(j)}-a_j^{\text{new}}K_j^{\text{new}}(p).
$$

If every trial fails, HGCM leaves the old contribution out of the residual and clears that flash's anchor.
Each refit uses the latest values for the other flashes. This is a coordinate update on the shared residual.
HGCM visits the accepted flashes in their insertion order.

### Relationship to simultaneous least squares

Consider a reference problem with fixed centers, one common usable window, and one constant background.
Let the columns of $K$ contain the trial kernels on that window.
Let $M=\mathbb I-\mathbf 1\mathbf 1^\mathsf T/n$ remove the mean over the window.

$$
\min_{b,\boldsymbol a}\left\|\boldsymbol z-b\mathbf 1-K\boldsymbol a\right\|_2^2
\quad\Longrightarrow\quad
\min_{\boldsymbol a}\left\|M\boldsymbol z-MK\boldsymbol a\right\|_2^2.
$$

For this reference problem, the unconstrained amplitudes satisfy the normal equations.

$$
(K^\mathsf T M K)\boldsymbol a=K^\mathsf T M\boldsymbol z.
$$

The off-diagonal term $k_i^\mathsf T M k_j$ couples amplitudes where profiles overlap.
With the other amplitudes fixed, the equation for $a_j$ becomes

$$
a_j=
\frac{k_j^\mathsf T M\bigl(\boldsymbol z-\sum_{\ell\ne j}a_\ell k_\ell\bigr)}
     {k_j^\mathsf T M k_j}.
$$

This equation gives the same one-amplitude formula as the local fit on that window.
The default `:profile` method uses a bounded sequence of local updates with moving centers, local windows, and amplitude gates.
Each gain uses the constant-only reference error for its own trial window.
The returned solution depends on the seeds and the number of passes.

### Why very close flashes are difficult

For two fixed kernels in the reference problem, let $V_j=k_j^\mathsf T M k_j$ and $U=k_1^\mathsf T M k_2$.
Define the correlation of the mean-removed kernels as $\rho=U/\sqrt{V_1 V_2}$.
Their two-amplitude normal matrix has determinant

$$
\det
\begin{pmatrix}
V_1 & U\\
U & V_2
\end{pmatrix}
=V_1V_2-U^2=V_1V_2(1-\rho^2).
$$

Let $C_j=k_j^\mathsf T M\boldsymbol z$.
When the determinant is positive, the unconstrained solution of the two-amplitude reference problem is

$$
a_1=\frac{V_2 C_1-U C_2}{V_1V_2-U^2},
\qquad
a_2=\frac{V_1 C_2-U C_1}{V_1V_2-U^2}.
$$

As the centers approach one another, the kernels become similar. Then $\rho$ approaches one.
The small denominator makes the individual amplitudes sensitive to changes in $C_1$ and $C_2$.
The data constrain their combined signal more strongly than either amplitude.
When two kernels are identical, the determinant is zero and only their summed amplitude is identifiable.
Weak residual seeds, the finite search, masking, and the separation rule can also prevent a split.

## Finish the group and return detections

In `:profile` mode, each pass searches for seeds, inserts accepted flashes, and refits the accepted list.
`passes` sets the maximum number of passes. An empty seed list ends the search early.
HGCM then performs one final refit. In either profile mode, if the optional pair test is enabled,
HGCM completes it before returning detections for the group.

HGCM converts the local grid coordinates to one-based frame coordinates.
For a residual box that starts at $(x_{\min},y_{\min})$, the reported center is

$$
(x_{\mathrm{frame}},y_{\mathrm{frame}})
=\left(x_{\min}-1+\frac{q_x}{N},\ y_{\min}-1+\frac{q_y}{N}\right).
$$

Each detection uses `method=:profile`. Its `weight` is the fitted amplitude. Its `area` is $n_G$, the original group area.
Every detection from the group carries the same area.
The fitted signal integrated over the full kernel would be $a_j\sum_p K_j(p)$.
For a count histogram, each accepted detection contributes one count at its reported position.
Both `centroid!` and `foreach_detection!` emit the final fitted detections in the same order.
See `refit_flashes!` and `fit_component!`. [Julia implementation](../src/flash_fit.jl)

## Fit candidates from the full gradient scan

With `overlap_method=:joint_profile`, HGCM collects gradient candidates once per group.
`merge_radius` controls candidate merging in that scan. HGCM fits the sum of the
candidate profiles and a shared constant background to the same pixels.
It excludes saturated pixels and above-threshold pixels that belong to other groups.

At fixed positions, HGCM updates the amplitudes by nonnegative least squares on a shared residual.
It alternates those amplitude sweeps with subpixel position refinement for up to `passes` rounds.
Before accepting each flash, it also checks the amplitude above a local background.
This helps reject gradient peaks on broad pedestals.
The `early_seed_cutoff` and `gradient_warm_start` options apply to the default residual-peak search.
[Gradient-seeded profile fitting code](../src/flash_joint.jl)

### Follow a joint fit from seeds to hits

1. Collect the gradient candidates. Add seeds for clipped regions when available.
   Check group membership, pixel ownership and separation. Start each accepted amplitude at zero.
2. Solve for the amplitudes. During a refinement round, restore each flash in turn.
   Test eight neighbors at each step size. With four subpixel phases, the steps are ½ and ¼ pixel.
3. Solve for the amplitudes again. Stop if no center moved or after `passes` rounds.
4. Check each surviving flash against a local background with its neighbors subtracted.
   Both the joint and local amplitudes must reach `min_amplitude`.
   After a removal pass, solve again and repeat the checks until the list is stable.
5. If you enable the [pair test](#test-one-flash-versus-two), test each original survivor once.
   After any successful splits, solve for the amplitudes again and repeat the removal checks.

The amplitude solver can adjust many flashes in one group.
The pair test asks a separate question about one survivor at a time.
More refinement rounds cannot supply a missing seed.
The [Xe study](model-experiment.html#methods) used the experimental spatial solver.
Its “+4” rows also used the pair test.

### Reuse template statistics

The default `joint_solver=:reference` scans each template again on every
amplitude sweep. Set `joint_solver=:optimized` in `FlashFit` to reuse the
parts that stay constant while positions are fixed.

Let $n$ be the number of visible pixels in the group fit, $R$ the current
residual before background subtraction, and $K_i$ the shifted template for
flash $i$. Treat the template as zero outside its window. All sums below
exclude masked pixels. For each flash, the solver stores the window bounds,
the subpixel phase and two numbers

$$
S_i = \sum K_i, \qquad D_i = \sum K_i^2 - S_i^2/n.
$$

Each sweep still reads the latest residual. For a valid window the solver
updates the amplitude in the original candidate order using

$$
a_i' = \max\left(0, a_i + \frac{\sum K_i R - S_i (\sum R)/n}{D_i}\right).
$$

It immediately subtracts $(a_i'-a_i)K_i$ from the residual. The next
candidate sees this change even when the two templates overlap.
Both solvers use the same visibility checks, stopping tolerance and limit
of 32 sweeps per solve.

The optimized solver can read two consecutive templates together if
neither update can change a pixel used by the other dot product.
For matching windows with 13 columns inside the image, HGCM first
needs to know which pixels can have nonzero weights. It uses the full
window unless it has verified a smaller box as described below.
Each dot product uses the original pixel order and its own mask.
HGCM reads the templates one at a time when it cannot prove independence.

Even two distant flashes share the same background. Suppose the first
amplitude changes by $\Delta a_i$. The second dot product is still valid,
but the residual sum changes by $-\Delta a_i S_i$. HGCM updates that sum
before it calculates the second amplitude. This keeps the same sequence
of decisions as the reference solver. Reading windows together does
not enable the one-versus-two flash test.

### Experimental sparse Gram solver

Select `joint_solver=:gram` in `FlashFit` and `overlap_method=:joint_profile`
in `Settings`. The default joint solver remains `:reference`.
The sparse solver changes the fixed-position amplitude calculation.
It uses the optimized position search, the same pruning rule and the
same optional one-versus-two test.

Suppose the amplitudes change many times before the centers move.
The overlap of two templates stays the same throughout these sweeps.
HGCM needs only one coefficient for the visible part of their intersection.
For residual $R$, define

$$
G_{ij}=\sum_p K_i(p)K_j(p),\qquad
P_i=\sum_p K_i(p)R(p),\qquad T=\sum_p R(p).
$$

The solver starts each solve with the actual residual, which already
includes the effect of the starting amplitudes. It uses the same
nonnegative amplitude formula as above. When amplitude $a_i$ changes
by $\Delta a_i$, the updates are

$$
P_j \gets P_j-\Delta a_i G_{ij},\qquad
T \gets T-\Delta a_i S_i .
$$

Each row stores only nonzero interactions with other flashes. The
diagonal follows from $G_{ii}=D_i+S_i^2/n$ for a usable window. A
distant flash can have $G_{ij}=0$ and still see a different background
through $T$. This scalar supplies the dense correction $-S_i S_j/n$
without storing a dense matrix.

HGCM locates neighboring templates in spatial bins. It stores each
overlap in both rows. Moving a center
invalidates its incident edges. Pruning removes the corresponding
interactions. Each new group starts with an empty graph, so a change
of mask or calibration cannot reuse an old coefficient.

After the last sweep HGCM subtracts each flash's net change from the
residual image once. The position search and pruning then see that
updated image. The candidate order, tolerance and 32-sweep limit stay
the same. Each worker allocates its own graph on first use. In a group
where every template touches every other template, the number of stored
interactions can grow quadratically. Short solves can cost more to set
up than they save.

**Rounding can change the result.** Accumulating changes to $P_j$ and
applying one net residual update can round differently from updating
each pixel after every amplitude change. A near tie or a threshold
decision can therefore change a detection. Use the pixel solvers for
exact comparisons. [Sparse solver code](../src/joint_gram.jl)

#### Reuse template overlaps across frames

Two fully visible templates with no masked samples have the same overlap
wherever they lie on the detector, provided their subpixel phases and
relative displacement stay the same. For example, moving both flashes
three pixels to the right leaves their coefficient unchanged.

When you construct a `FlashFit` with `joint_solver=:gram`, HGCM prepares
the following cross-correlations from the shifted calibration templates.
Here $(d_x,d_y)$ is the integer origin of the second kernel minus that
of the first. Each phase $\phi$ specifies both subpixel offsets.

$$
C_{\phi_i,\phi_j}(d_x,d_y) =
\sum_{x,y} K_{\phi_i}(x,y) K_{\phi_j}(x-d_x,y-d_y).
$$

The solver reads $G_{ij}$ from this table for complete, unmasked
supports. It sums the products directly for cropped windows or masks
in the support, including saturation and neighboring groups. A mask
in verified zero padding cannot affect a product. Both paths add the
products in the same order. The table does not store the background
correction or any frame data.

Reuse one calibration across frames and workers. With `subpixels=s`
and padded kernel dimensions $w$ and $h$, the table holds
$(2w-1)(2h-1)s^4$ double-precision values. An 11 × 11 profile produces
13 × 13 kernels. The table uses 1.22 MiB at `s=4` and 19.53 MiB at
`s=8`. HGCM skips the table if its values would exceed 32 MiB or the
full calculation before symmetry would require more than $2^{28}$
products. Direct calculation then handles all pairs. Other solvers
skip table preparation entirely.

### Experimental active-set amplitude updates

Select `joint_solver=:active` in `FlashFit` with
`overlap_method=:joint_profile`. The default joint solver is still
`:reference`. Select `:gram` to use the same sparse graph without
screening. All three use the same calibration inputs.

For a fixed set of centers, define the negative gradient of half the
squared error after removing the shared background,

$$
g_i=P_i-S_i T/n,\qquad D_i=G_{ii}-S_i^2/n.
$$

When $D_i>0$, a positive amplitude is optimal along its coordinate if
$g_i=0$. An amplitude at zero is optimal if $g_i\leq 0$, because it
cannot decrease further. The trial change before enforcing the lower
bound is $s_i=g_i/D_i$. A full update gives
$a_i'=\max(0,a_i+s_i)$.

With at least 32 remaining candidates, each worker packs the fixed
coefficients, including $S_i/n$ and $1/D_i$, into a reusable buffer.
For smaller solves it uses ordinary Gram sweeps. The active set is
determined during each scan in the original candidate order.

- At zero, skip an update when $s_i$ is at or below the screening limit.
- Above zero, skip an update only when $|s_i|$ is within the limit and
  the proposed amplitude remains positive. A move to zero still runs.
- Otherwise apply the projected update, including the changes to the
  shared background and all overlapping neighbors.

The solver rechecks each skipped candidate on the next sweep. A bright
flash on the opposite side of the group can change $T$, so even a
candidate with no neighbors can become active again.

The stopping tolerance is $\tau=0.001\,a_{\min}$. The screening limit
is zero on the first sweep and every fourth sweep, including sweep 32.
On other sweeps the limit stays zero until a change larger than $\tau$
has already forced another sweep. Only then can the fitter defer steps
up to $\tau/4096$. At a 60 ADU minimum, that is about 0.00001465 ADU.
Any sweep that declares convergence therefore checks all coordinates
without deferring a nonzero change. The 32-sweep cap can still stop a
solve before convergence.

These limits are engineering choices. The screening limit bounds one
deferred step, not the final amplitude error. Caching the reciprocals
also changes rounding. Small changes can influence the next position
search or a cutoff decision. Compare against `:gram` on your own data
before using this mode for spectra. [Active solver code](../src/joint_active.jl)

### Experimental spatial joint solver

Select `joint_solver=:spatial` in `FlashFit` and
`overlap_method=:joint_profile` in `Settings`. This is an experimental
parallel implementation of `:active`. It has the same numerical limitations
relative to `:gram`. The default joint solver remains `:reference`.

A spatial parallel workspace gives the largest connected groups to free
workers first. Each group has its own background, pixel buffer and list
of candidate centers. Inside a group, helpers share two operations.

1. **Build the sparse matrix.** With at least 128 candidate slots, workers
   calculate the template windows and projections for retained candidates.
   After the spatial bins are ready, each worker fills its own rows. For two
   overlapping templates, one worker can calculate $G_{ij}$ while another
   calculates $G_{ji}$. This repeats a product but avoids two workers writing
   the same row. Each neighbor occurs once per row. A change to amplitude
   $i$ therefore updates any one neighboring projection only once.
2. **Test hidden pairs.** With a finite split cutoff and at least 32 retained
   candidates, HGCM schedules proposals by the detector pixels they can touch.
   Each trial can move up to two pixels. The protected region includes the
   full patch, both new profiles and the search for nearby centers. Proposals
   that touch a common tile run in the original order. Independent proposals
   can run together. Each has a reserved output slot. HGCM removes unused
   slots in proposal order and fixes the owner indices before refitting.

The amplitude sweeps and the position search keep the original candidate
order. To see why, let $s_i$ be the sum of template $i$ on visible pixels
and $N$ the number of visible pixels. Eliminating the shared background
changes the interaction between templates to

$$
G^{\mathrm{centered}}_{ij} = G_{ij} - \frac{s_i s_j}{N}.
$$

Even when the two templates share no pixels, the second term can be
nonzero. Changing one amplitude changes the background used to score
the next. A single background snapshot for a whole round can therefore
change a cutoff decision.

Serial calls, non-strided inputs, one worker and other schedules use the
ordinary active solver within each group. Smaller jobs skip the associated
parallel stage. The thresholds control scheduling only. They do not change
the minimum spot area or the split cutoff. Dense groups with many dependent
proposals can still take longer than the interval between frames.

[Joint solver code](../src/joint_spatial.jl) ·
[Live example](live-processing.md#spatial-scheduling-for-joint-fits)

### Skip multiplications by zero

An 11 × 11 measured profile can have a ring of zeros around its edge.
That leaves nine samples along each axis. Interpolation can spread
those samples over ten pixels when HGCM shifts the profile. The fit
still uses a padded 13 × 13 window.

When you build an optimized `FlashFit`, HGCM checks every shifted
template. If each one is exactly zero outside its proposed 10 × 10
box, the solver can use 100 terms instead of 169 for the dot product
on a complete window. The box moves with the subpixel shift. Even one
nonzero coefficient outside a box disables this shortcut. Other template
sizes and windows cut by the image edge keep their full available extent.

When the amplitude changes by $\Delta a_i$, each residual pixel changes
by $-\Delta a_i K_i$. Outside the verified box, $K_i$ is zero. HGCM
therefore updates only the same 100 pixels during amplitude sweeps.
HGCM still counts visible pixels across all 169 pixels. At least 85
must be visible. If a missing pixel lies outside the box, it affects
this count but cannot change the dot product. HGCM checks for missing
pixels on each sweep only if the box itself contains a missing pixel.

Within each column of ten pixels, HGCM updates the first eight residuals
together and the last two individually. When reading two independent
boxes, it also multiplies eight pixel values by their template weights
together. It adds the products one at a time in the original order.
This preserves the rounding of the reference calculation. HGCM still
updates the shared background after each flash.

The box can start at column 2 or 3 of the padded template. Suppose the
anchor pixels of two flashes are 11 columns apart. Even if the first
box shifts toward the second, their starting columns are at least 10
columns apart. The two 10-column boxes cannot share a pixel.

| Anchor separation along one axis | Closest possible starts | Can HGCM read the boxes together? |
|---|---|---|
| 10 pixels | 9 pixels apart | Only if the other axis separates them |
| 11 pixels | 10 pixels apart | Yes |
| 12 pixels | 11 pixels apart | Yes |

This check applies only to two usable, complete windows with verified
boxes. It controls the order of reads. It does not change the minimum
separation for accepting two flashes.

HGCM rebuilds the cache for each new amplitude solve, including after
position changes, pruning or accepted pair splits. Each workspace allocates
its own buffer on first use and reuses the storage. Small groups that
converge quickly can gain little from the extra preparation.
[Window and residual code](../src/joint_cache.jl)

### Score eight trial positions together

For each flash, HGCM tests eight moves around its current position.
With `subpixels=4`, it first tries half-pixel steps. It then tries
quarter-pixel steps around the winner. All eight moves **within one
step** see the same residual image and shared background.

When `joint_solver=:optimized` and the template passes the zero-weight
check, HGCM can score those eight moves together on this grid. It aligns
the eight shifted templates with the detector pixels. Their 10 × 10 boxes
fit inside one 11 × 11 square. HGCM reads each visible pixel in that
square once and uses its value in eight separate sums. It skips masked
pixels in all eight sums. Each trial keeps the original pixel order.

Three different regions matter here.

| Region | Purpose |
|---|---|
| 11 × 11 | Contains all potentially nonzero weights for one step |
| 13 × 13 | Determines whether an individual trial has enough visible pixels |
| 15 × 15 | Covers every trial window over both steps for this flash |

Each trial needs at least 85 visible pixels out of 169. If the 15 × 15
region has at most 84 missing pixels, even the worst case leaves
$169-84=85$ visible pixels. With more missing pixels or a cropped region,
HGCM checks each window separately. A trial can still pass this check.

HGCM considers the scores in the original order. A move must improve the
score, stay in the connected group and satisfy the minimum separation.
An equal score keeps the earlier position. HGCM finishes one flash and
updates the residual before moving to the next flash.

The aligned weights contain 242 KiB of data per eligible calibration.
Julia can reserve extra capacity when it grows the weight vectors. In
the Julia 1.12.4 benchmark the calibration retained 810 KiB more in
total. Workers share this storage. Reuse the `FlashFit` object across
frames to pay this cost once. Other subpixel grids and templates keep
the individual scoring path. The reference solver and the default
profile fitter do not need these weights.

## Test one flash versus two

Set `split_min_rms_gain` to a finite positive value to run the pair test after either initial fit.
The default, `Inf`, skips it. HGCM tests each originally fitted spot once.
It adds that spot back into the residual and keeps the other fitted spots subtracted.
HGCM compares one profile with two on the same visible pixels, fitting a constant background for each model.
At each trial pair of positions, it solves the two amplitudes together.

Let $M$ be the number of visible pixels in the comparison patch, and let
$\mathrm{SSE}_1$ and $\mathrm{SSE}_2$ be the sums of squared pixel residuals.
HGCM accepts a pair only if

$$
\sqrt{\frac{\mathrm{SSE}_1-\mathrm{SSE}_2}{M}} \ge \texttt{split\_min\_rms\_gain}.
$$

Both fitted amplitudes must reach `min_amplitude`. The pair must meet `min_separation` and
respect the separation from other fitted centers. HGCM reports an accepted pair as two detections.
In `:joint_profile` mode, it solves the group's amplitudes again after accepting any splits.
[Pair fitting code](../src/flash_split.jl)

### How the optimized pair test uses the template boxes

With `joint_solver=:optimized` and a calibration that passes the
[zero-weight check](#skip-multiplications-by-zero), HGCM uses the same
10 × 10 boxes for the pair test. For each proposed center it sums the
template weights, their squares and their products with the measured
signal inside that template's box. It skips masked pixels and clips
each box to the comparison patch.

Only the part where both boxes overlap can contribute to the product
of the two templates. For example, if the boxes are three pixels apart
along one axis and aligned along the other, at most 7 × 10 pixels
contribute. The shared background still couples the two amplitudes.
For templates $K_1$ and $K_2$ with visible sums $S_1$ and $S_2$, the
cross term after background subtraction is

$$
\sum_{p\,\text{in both boxes and visible}} K_1(p)K_2(p)
- \frac{S_1 S_2}{M}.
$$

Here $M$ still counts **all visible pixels in the original patch**.
The background estimate and the split cutoff use that same count,
even if the two boxes have no pixels in common.

## Calibrate and validate the fit

Use known overlaps to select `min_amplitude` and `min_separation`.
Include isolated flashes, close pairs with unequal amplitudes, dense patches, and patches without flashes.
Use measured flash shapes and representative detector noise and backgrounds.
Measure recall, false detections, count bias, and position error by separation and local density.

| Option | Effect |
| --- | --- |
| `min_amplitude` | Minimum fitted peak amplitude after refinement. In `:profile` mode, it also applies at unmasked seeds by default. |
| `early_seed_cutoff` | Apply the amplitude cutoff at unmasked seeds when `true` (default). Set to `false` to apply it only after refinement. |
| `min_separation` | Sets the minimum center distance within a group. Default is 1.5 pixels. The anchor rule applies separately. |
| `passes` | Bounds seed-search rounds in `:profile` and position-refinement rounds in `:joint_profile`. Default is 3. |
| `subpixels` | Sets the positive integer number of grid subdivisions per pixel along each axis. Default is 4. Kernel storage grows as $N^2$. |
| `saturation` | Masks pixels at or above the supplied value during profile fitting. Default is `Inf`. Group labeling still uses the supplied image. |
| `overlap_area` | Selects which groups enter overlap handling. |
| `overlap_method` | Chooses the initial fit. Default is `:profile`. |
| `joint_solver` | Selects the amplitude solver for `:joint_profile` only. Default is `:reference`. Use `:optimized` to reuse template statistics, `:gram` for sparse updates or `:active` for experimental active-set screening. Use `:spatial` to share work on the active fit. |
| `merge_radius` | Merges gradient candidates in `:gradient` and `:joint_profile`. Default is 1.5 pixels. |
| `split_min_rms_gain` | Sets the minimum score for the optional pair test after either profile fit. Default is `Inf`, which skips the test. |

Use the same centering, inversion, and normalization to compare energy spectra.
Agreement between spectra measures agreement between methods. Known flash positions and counts provide the reference for accuracy.
