## Computer Vision - Single-View 3D Reconstruction (San Maurizio)

This project shows a full **single-view geometry pipeline**: from a single photo, extract features, estimate vanishing geometry, rectify a plane, calibrate the camera, and reconstruct a diagonal arc in 3D on a cylindrical vault.

### Quick links
- **Report (full details)**: `main.tex`
- **Printed numeric results**: `output.txt` (values match the report)
- **Input image**: `San Maurizio.jpg`

## Problem statement (given by the assignment)

The scene is a **cylindrical vault** with:
- **Two families of diagonal arcs**: \(A=\{a_i\}\) and \(B=\{b_j\}\)
- **Nodal points** \(N_{ij}\) where arcs from different families intersect
- **Straight segments** that are either vertical or horizontal, with the horizontal ones **parallel to the cylinder axis**
- **Known spacing** between neighboring arcs of the same family: \(d=1\)

The assignment also provides visual guidance (arc families, nodal points, and example useful straight segments):

| Arc families + nodal points | Example useful straight segments |
| --- | --- |
| ![Arc families and nodal points](images/image_1_homework_2.png) | ![Useful straight segments](images/image_2_homework_1.png) |

## Results preview (what you get at the end)

**Final 3D reconstruction + cylinder model**

![Final 3D reconstruction](images/3d_plot_reconstructed.png)

**Multiple 3D views**

| View 1 | View 2 | View 3 |
| --- | --- | --- |
| ![v1](images/3d_plot_reconstructed_v1.png) | ![v2](images/3d_plot_reconstructed_v2.png) | ![v3](images/3d_plot_reconstructed_v3.png) |

---

## Step-by-step pipeline (with key images)

### Step 0 - Input

![Input image](San%20Maurizio.jpg)

### Step 1 - Feature extraction (edges, lines, arc edgepoints)

Goal: get reliable **straight lines** (architecture) and clean **curve edgepoints** (diagonal arcs).

Math (very short):

- **Canny edges** are based on image gradients (high gradient magnitude means “edge”):

$$
\|\nabla I\| = \sqrt{I_x^2 + I_y^2}.
$$

- **Hough lines** use the normal form \((\rho,\theta)\):

$$
\rho = x\cos\theta + y\sin\theta.
$$

| Canny edges (for lines) | Final arc edgepoints overlay |
| --- | --- |
| ![edges](images_feature_extraction/edges_detected_total.png) | ![arc overlay](images_feature_extraction/auto_arc_edgepoints_overlay.png) |

Main scripts:
- `hmw_0_feature_lines_vh.m`
- `hmw_0_feature_arcs_edgepoints.m`

### Step 2 - Vanishing geometry (vanishing points + vanishing line)

Goal: estimate the scene’s projective geometry from parallel directions:
- vertical vanishing point
- axis-direction vanishing point
- across-nave (perpendicular-to-axis) vanishing point
- vanishing line of a plane perpendicular to the cylinder axis

| Selected points/segments | Vanishing overlay |
| --- | --- |
| ![selected](images/points_selected.png) | ![vanishing overlay](images/vanishing_plot.png) |

Math (core idea):

- Build image lines from point pairs: \(\boldsymbol{\ell}_{x,y} = \mathbf{x}\times\mathbf{y}\)
- Vanishing point from two parallel-direction lines:

$$
\mathbf{v} = \boldsymbol{\ell}_1 \times \boldsymbol{\ell}_2.
$$

- Vanishing line of a plane from two vanishing points on that plane:

$$
\boldsymbol{\ell}'_\infty = \mathbf{v}_{vertical} \times \mathbf{v}_{\perp}.
$$

Script:
- `hmw_1_2_vanishing_points_and_lines.m`

### Step 3 - Perpendicular arc construction + conic fit

Goal: build a set of points that lie on a plane perpendicular to the axis (cross-section), then fit a conic.

| Perpendicular-arc construction | Fitted conic |
| --- | --- |
| ![perp arc](images/perp_arc.png) | ![conic](images/conic.png) |

Math (harmonic midpoint + conic):

- Along an axis-parallel line, the “projectively correct midpoint” \(M\) is defined by a **harmonic division**:

$$
CR(P,Q;M,V) = -1,
$$

where \(V\) is the axis vanishing point on that line. With a 1D parameterization \(X(t)=P+t(Q-P)\), this gives:

$$
t_M=\frac{t_V}{2t_V-1},\qquad M = P + t_M(Q-P).
$$

- Conic (ellipse) implicit form:

$$
\mathbf{x}^\top C\,\mathbf{x} = 0,\qquad \mathbf{x}=[x,y,1]^\top.
$$

Scripts:
- `hmw_3_1_compute_perp_arc_from_ab.m`
- `hmw_3_2_extra_fit_arc_conic.m`

### Step 4 - Affine rectification + Euclidean (metric) rectification

Goal: rectify the plane so that:
- parallel lines are parallel (affine)
- the cross-section conic becomes a circle (Euclidean / metric upgrade)

| Affine rectification (ROI) | Euclidean rectification (circle check) |
| --- | --- |
| ![affine](images/affine.png) | ![euclidean](images/euclidean.png) |

Math (rectification in two steps):

- **Affine rectification** sends the plane vanishing line \(\boldsymbol{\ell}'_\infty=[\ell_1,\ell_2,\ell_3]^\top\) to the line at infinity:

$$
H_A =
\begin{bmatrix}
1 & 0 & 0\\
0 & 1 & 0\\
\ell_1 & \ell_2 & \ell_3
\end{bmatrix}.
$$

- Conic transfer under a homography:

$$
C' \sim H^{-\top}\,C\,H^{-1}.
$$

- **Metric upgrade (Euclidean)** uses the circle constraint: after the final homography, the cross-section conic should be a circle (no \(xy\) term and equal \(x^2\)/\(y^2\) terms).

Script:
- `hmw_3_3_euclidean_rectification.m`

### Step 5 - Camera calibration (intrinsics K)

Goal: estimate the camera intrinsics matrix **K** using:
- homography constraints from the rectified plane
- orthogonality constraints from vanishing points

Script:
- `hmw_4_calibration.m`

Outputs:
- `matfiles/calibration_K.mat`
- `output.txt` (prints K and residuals)

Math (IAC constraints):

- Intrinsics matrix \(K\) and IAC \(\omega\):

$$
\omega = K^{-\top}K^{-1}.
$$

- Plane-homography constraints (with \(H=[h_1\ h_2\ h_3]\)):

$$
h_1^\top \omega h_2 = 0,\qquad
h_1^\top \omega h_1 - h_2^\top \omega h_2 = 0.
$$

- Orthogonality of two scene directions from vanishing points:

$$
\mathbf{v}_a^\top\,\omega\,\mathbf{v}_b = 0.
$$

### Step 6 - 3D reconstruction (arc points + cylinder axis)

Goal: reconstruct ~12 points of a diagonal arc in the **camera frame** by:
- back-projecting pixels to rays using K
- intersecting rays with the reconstructed cylinder model
- setting metric scale using the given spacing d=1 between neighboring arcs

| 3D overview | Spacing/scale check |
| --- | --- |
| ![3d](images/3d_plot.png) | ![spacing](images/spacing.png) |

Math (back-project + intersect):

- Back-project pixels to a 3D ray direction (camera frame):

$$
\tilde{\mathbf{d}} \propto K^{-1}\mathbf{u},\qquad
\mathbf{d}=\frac{\tilde{\mathbf{d}}}{\|\tilde{\mathbf{d}}\|},\qquad
\mathbf{X}(s)=s\mathbf{d}.
$$

- Cylinder axis \(\mathcal{L}(\lambda)=\mathbf{C}_0+\lambda\mathbf{a}\) and radius \(R\). Using the projector

$$
P = I - \mathbf{a}\mathbf{a}^\top,
$$

the cylinder surface condition is:

$$
\|P(\mathbf{X}-\mathbf{C}_0)\|^2 = R^2.
$$

Substituting \(\mathbf{X}(s)=s\mathbf{d}\) gives a quadratic in \(s\) (two intersections: near/far side).

- Metric scale from the given spacing \(d=1\):

$$
s = \frac{d}{\widehat{d}}.
$$

Scripts:
- `hmw_5_6_3d_arc_core.m`
- `hmw_5_6_3d_arc_plot.m`

---

## How to run (MATLAB)

Open MATLAB in the project root folder and run, in order:

1. `hmw_0_feature_lines_vh.m`
2. `hmw_0_feature_arcs_edgepoints.m`
3. `hmw_1_2_vanishing_points_and_lines.m`
4. `hmw_3_1_compute_perp_arc_from_ab.m`
5. `hmw_3_2_extra_fit_arc_conic.m`
6. `hmw_3_3_euclidean_rectification.m`
7. `hmw_4_calibration.m`
8. `hmw_5_6_3d_arc_core.m`
9. `hmw_5_6_3d_arc_plot.m`

Notes:
- Recommended: MATLAB + Image Processing Toolbox.
- Intermediate `.mat` files go to `matfiles/`.
- Figures go to `images/` and `images_feature_extraction/`.

## Repo structure

- `core_functions/` : reusable geometry and utility functions
- `images/` : report figures (vanishing, rectification, 3D)
- `images_feature_extraction/` : feature extraction figures (edges/lines/arc overlays)
- `matfiles/` : intermediate results saved as `.mat`
- `pdf/` : provided assignment PDF


