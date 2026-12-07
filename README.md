# Triangular Photonic Crystal: Plane-Wave Expansion Analysis

A numerical study of the photonic band structure and band-gap properties of a two-dimensional triangular-lattice photonic crystal using the Plane-Wave Expansion (PWE) method in MATLAB.

The project investigates both TE and TM polarizations, evaluates the band structure along high-symmetry directions, and examines the band-gap behavior across the first Brillouin zone. Numerical convergence is also assessed with respect to the plane-wave basis size and Brillouin-zone sampling density.

## 1. Physical Model

The system consists of a two-dimensional triangular lattice of circular dielectric rods embedded in air.

| Parameter | Value |
|---|---:|
| Lattice constant, $a$ | $1$ |
| Rod radius, $r$ | $0.20a$ |
| Rod refractive index, $n_{\mathrm{rod}}$ | $3.4$ |
| Background refractive index, $n_{\mathrm{bg}}$ | $1.0$ |
| Rod relative permittivity, $\epsilon_{\mathrm{rod}}$ | $11.56$ |
| Background relative permittivity, $\epsilon_{\mathrm{bg}}$ | $1.0$ |

The primitive lattice vectors are

$$
\mathbf{a}_1=a(1,0),
$$

$$
\mathbf{a}_2=a\left(\frac{1}{2},\frac{\sqrt{3}}{2}\right).
$$

The corresponding reciprocal lattice vectors are

$$
\mathbf{b}_1=\frac{2\pi}{a}
\left(1,-\frac{1}{\sqrt{3}}\right),
$$

$$
\mathbf{b}_2=\frac{2\pi}{a}
\left(0,\frac{2}{\sqrt{3}}\right).
$$

The reciprocal lattice is used to construct the plane-wave basis and sample the first Brillouin zone.

## 2. Theoretical Background

### 2.1. Plane-Wave Expansion Method

The electromagnetic fields in a periodic dielectric structure satisfy Maxwell's equations and Bloch's theorem.

The periodic dielectric function is expanded in a Fourier series:

$$
\epsilon(\mathbf{r})=
\sum_{\mathbf{G}}
\epsilon_{\mathbf{G}}e^{i\mathbf{G}\cdot\mathbf{r}},
$$

where $\mathbf{G}$ denotes a reciprocal lattice vector.

The electromagnetic eigenvalue problem is then expressed in a plane-wave basis. The resulting eigenfrequencies determine the photonic band structure.

The normalized frequency used throughout this project is

$$
\tilde{\omega}=\frac{\omega a}{2\pi c},
$$

where $\omega$ is the angular frequency and $c$ is the speed of light in vacuum.

### 2.2. Fourier Coefficients of the Dielectric Function

For circular dielectric inclusions, the geometrical form factor is

$$
F(G)=
\begin{cases}
\displaystyle\frac{\pi r^2}{A_{\mathrm{cell}}},
& G=0,\\[8pt]
\displaystyle\frac{2\pi r J_1(Gr)}
{A_{\mathrm{cell}}G},
& G\neq 0,
\end{cases}
$$

where $J_1$ is the first-order Bessel function of the first kind and $A_{\mathrm{cell}}$ is the unit-cell area.

The Fourier coefficients of the dielectric function are

$$
\epsilon_{\mathbf{G}_i-\mathbf{G}_j}
=
\epsilon_{\mathrm{bg}}\delta_{ij}
+
(\epsilon_{\mathrm{rod}}-\epsilon_{\mathrm{bg}})
F(|\mathbf{G}_i-\mathbf{G}_j|).
$$

The inverse dielectric function is also expanded in Fourier components:

$$
\eta_{\mathbf{G}_i-\mathbf{G}_j}
=
\frac{1}{\epsilon_{\mathrm{bg}}}\delta_{ij}
+
\left(
\frac{1}{\epsilon_{\mathrm{rod}}}
-
\frac{1}{\epsilon_{\mathrm{bg}}}
\right)
F(|\mathbf{G}_i-\mathbf{G}_j|).
$$

These Fourier coefficients are used to construct the polarization-dependent eigenvalue matrices.

### 2.3. TE and TM Polarizations

The two independent polarizations of the two-dimensional photonic crystal are calculated separately.

**TM polarization ($E_z$):**

The electric field is perpendicular to the periodicity plane. The eigenvalue problem is formulated as

$$
\mathbf{A}_{\mathrm{TM}}\mathbf{E}
=
\left(\frac{\omega}{c}\right)^2
\boldsymbol{\epsilon}\mathbf{E},
$$

where the diagonal elements of $\mathbf{A}_{\mathrm{TM}}$ are

$$
(A_{\mathrm{TM}})_{ij}
=
|\mathbf{k}+\mathbf{G}_i|^2\delta_{ij}.
$$

**TE polarization ($H_z$):**

The magnetic field is perpendicular to the periodicity plane. The corresponding matrix elements are

$$
(A_{\mathrm{TE}})_{ij}
=
\left[
(\mathbf{k}+\mathbf{G}_i)
\cdot
(\mathbf{k}+\mathbf{G}_j)
\right]
\eta_{\mathbf{G}_i-\mathbf{G}_j}.
$$

The eigenvalues of these matrices provide the photonic eigenfrequencies for each polarization.

## 3. Numerical Implementation

The calculations are implemented in MATLAB using two main scripts.

### `main.m` — Band Structure Calculation

This script calculates the TE and TM photonic band structures along the high-symmetry path

$$
\Gamma \rightarrow M \rightarrow K \rightarrow \Gamma.
$$

The resulting dispersion relations are plotted separately for the two polarizations.

### `main2.m` — Full Brillouin-Zone Analysis

This script extends the calculation beyond the high-symmetry path by evaluating the photonic bands throughout the first Brillouin zone.

The main computational steps include:

- Constructing a two-dimensional sampling grid in reciprocal space.
- Selecting the grid points located inside the first Brillouin zone.
- Calculating the TE and TM eigenfrequencies at each sampled wave vector.
- Extracting the frequency extrema of selected bands.
- Determining the corresponding band-gap widths.
- Investigating convergence with respect to the plane-wave basis size.

For the final full-zone calculation, the following numerical settings were used:

| Parameter | Value |
|---|---:|
| Plane-wave cutoff, $M$ | 14 |
| Number of plane waves | 841 |
| Brillouin-zone grid | $71\times71$ |
| Number of sampled $\mathbf{k}$-points | 3745 |
| Number of calculated bands | 6 |
| Eigenvalue solver | MATLAB `eigs` |

The number of plane waves is determined by

$$
N_G=(2M+1)^2.
$$

For $M=14$, this gives $N_G=841$.

## 4. Numerical Results

### 4.1. Photonic Band Structures

The band structures are calculated along the $\Gamma-M-K-\Gamma$ path for both polarizations.

**TE polarization**

![TE Band Structure](Results/Band_Structure/TE%20Band%20Structure.png)

**TM polarization**

![TM Band Structure](Results/Band_Structure/TM%20Band%20Structure.png)

### 4.2. Full Brillouin-Zone Sampling

To investigate the band-gap properties beyond the high-symmetry directions, the first Brillouin zone is sampled using a $71\times71$ grid. After restricting the grid to the hexagonal Brillouin zone, 3745 wave vectors are retained.

![Full Brillouin-Zone Sampling](Results/Full_BZ/Full%20Brillouin-Zone%20Sampling.png)

### 4.3. Frequency Distributions Across the Brillouin Zone

The frequency distributions of the selected bands are examined to identify their extrema and determine the corresponding forbidden frequency intervals.

**TE polarization — Band 4**

![TE Band 4 Frequency Distribution](Results/Full_BZ/TE%20Band4F-frequency%20Distribution.png)

**TE polarization — Band 5**

![TE Band 5 Frequency Distribution](Results/Full_BZ/TE%20Band5-Frequency%20Distribution.png)

**TM polarization — Band 1**

![TM Band 1 Frequency Distribution](Results/Full_BZ/TM%20Band1-Frequency%20Distribution.png)

**TM polarization — Band 2**

![TM Band 2 Frequency Distribution](Results/Full_BZ/TM%20Band2-Frequency%20Distribution.png)

### 4.4. Band-Gap Calculation

For two adjacent bands, the gap edges are determined from the maximum frequency of the lower band and the minimum frequency of the upper band:

$$
\omega_{\mathrm{lower}}^{\mathrm{edge}}
=
\max_{\mathbf{k}}\omega_n(\mathbf{k}),
$$

$$
\omega_{\mathrm{upper}}^{\mathrm{edge}}
=
\min_{\mathbf{k}}\omega_{n+1}(\mathbf{k}).
$$

The absolute gap width is

$$
\Delta\tilde{\omega}
=
\omega_{\mathrm{upper}}^{\mathrm{edge}}
-
\omega_{\mathrm{lower}}^{\mathrm{edge}}.
$$

The relative gap width is calculated as

$$
\Delta\tilde{\omega}_{\mathrm{rel}}
=
\frac{
\Delta\tilde{\omega}
}{
\left(
\omega_{\mathrm{upper}}^{\mathrm{edge}}
+
\omega_{\mathrm{lower}}^{\mathrm{edge}}
\right)/2
}
\times100\%.
$$

The full Brillouin-zone analysis focuses on the gap between TM bands 1 and 2, and the gap between TE bands 4 and 5.

**Final numerical results ($M=14$):**

| Quantity | TM (Bands 1–2) | TE (Bands 4–5) |
|---|---:|---:|
| Maximum lower-band frequency | 0.27922239 | 0.82668723 |
| Minimum upper-band frequency | 0.45010082 | 0.89912441 |
| Gap width | 0.17087843 | 0.07243718 |
| Relative gap width | 46.8595% | 8.3946% |

All frequencies are expressed in units of $\omega a/(2\pi c)$.

## 5. Numerical Convergence

The dependence of the calculated band gaps on the plane-wave basis size is examined while keeping the Brillouin-zone sampling fixed at 3745 points.

| Cutoff, $M$ | Plane waves, $N_G$ | TM gap width | TE gap width |
|---:|---:|---:|---:|
| 8 | 289 | 0.17091603 | 0.07829289 |
| 10 | 441 | 0.17089448 | 0.07685564 |
| 12 | 625 | 0.17088412 | 0.07571229 |
| 14 | 841 | 0.17087843 | 0.07243718 |

The TM gap width exhibits strong numerical stability over the tested basis sizes. The TE gap width, however, continues to change as the plane-wave basis is increased.

Therefore, the TM result shows good stability within the investigated range, whereas the TE result should be interpreted with the remaining basis-size dependence in mind.

The calculation was performed up to $M=14$; higher cutoffs were not included in this study.

## 6. Notes on the Numerical Results

- The reported band gaps are obtained from a finite sampling of the first Brillouin zone. Their numerical values therefore depend on both the plane-wave basis and the sampling density.
- The stability of the TM gap across the tested basis sizes indicates that this result is well established within the investigated numerical range.
- The TE gap exhibits a more noticeable dependence on the plane-wave cutoff and has not reached the same level of numerical stability.
- A complete photonic band gap requires an overlap between the forbidden frequency intervals of the TE and TM polarizations. The separate gap calculations presented here do not, by themselves, establish such an overlap.

## 7. Repository Structure

```text
Triangular-Photonic-Crystal-PWE/
│
├── README.md
│
├── Src/
│   ├── main.m
│   └── main2.m
│
├── Results/
│   ├── Band_Structure/
│   │   ├── TE Band Structure.png
│   │   └── TM Band Structure.png
│   │
│   └── Full_BZ/
│       ├── Full Brillouin-Zone Sampling.png
│       ├── TE Band4F-frequency Distribution.png
│       ├── TE Band5-Frequency Distribution.png
│       ├── TM Band1-Frequency Distribution.png
│       └── TM Band2-Frequency Distribution.png
│
├── Documentation/
│   ├── Theoretical_Background.md
│   └── Numerical_Method.md
│
└── LICENSE
```

## 8. Requirements

- MATLAB
- MATLAB's standard numerical computing and plotting functions
- MATLAB `eigs` for iterative eigenvalue calculations
- Bessel function `besselj` for the circular-inclusion Fourier coefficients

No external MATLAB toolboxes are required for the core calculations.

## 9. Scope and Future Work

This project provides a numerical framework for investigating photonic band structures and polarization-dependent band gaps in two-dimensional periodic dielectric systems.

Possible extensions include:

- Further convergence analysis using larger plane-wave bases.
- Increasing the Brillouin-zone sampling density.
- Explicit evaluation of the overlap between TE and TM forbidden intervals.
- Investigation of the effects of geometrical and dielectric parameters on the photonic band structure.
- Extension to other lattice geometries and dielectric configurations.

## Author

**Douman**

PhD Student in Photonics  
Computational Photonics and Theoretical Physics

GitHub: [douman-photonics](https://github.com/douman-photonics)
