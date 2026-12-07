# Wake Dynamics of a Pitching Floating Offshore Wind Turbine: A Local-Thrust Actuator Disk Approach

**Author:** Warre Yacef — M.Sc. in Electromechanical Engineering: Aeronautics (BRUFACE: VUB & ULB, 2025–2026)  
**Executive Summary:** [2-Page 2-Column Project Summary (PDF)](summary/FOWT_LocalThrust_ADM_Summary.pdf)  
**Full Master's Thesis:** [2026_EM-Aero_Yacef.pdf](2026_EM-Aero_Yacef.pdf)

---

## Overview

Floating offshore wind turbines (FOWTs) unlock deep-water wind resources, but wave-induced platform pitch alters rotor inflow and downstream wake dynamics. Standard Actuator Disk Models (ADMs) in URANS scale efficiently to wind-farm domains, yet are blind to rigid-body mesh motion and distribute thrust uniformly across the rotor.

This repository provides a **motion-aware, local-thrust Actuator Disk Model (`actuationDiskSourceBF`)** implemented in **OpenFOAM v2406** (`C++`) for incompressible URANS ($k$–$\varepsilon$) simulations of the **IEA 15-MW** reference turbine ($D = 240\text{ m}$, $U_\infty = 10.59\text{ m/s}$) using an **Arbitrary Mesh Interface (AMI)** for prescribed sinusoidal pitch motion.

### Core Solver Modifications (`src/actuationDiskSourceBF/`)

1. **Per-Cell Rigid-Body Mesh Velocity (`calcMeshVelocity()`):** Parses `tabulated6DoFMotionCoeffs` from `dynamicMeshDict` and evaluates $\vec{U}_{\mathrm{mesh},i} = \vec{V}_{\mathrm{trans}} + \vec{\omega} \times (\vec{C}_i - \vec{C}_{\mathrm{CoG}})$ at every actuator disk cell.
2. **Dynamic $C_T$ Modulation (`A_T()`):** Modulates the static thrust coefficient ($C_{T,0} = 0.799$) as $C_T(t) = C_{T,0} + A_T(\theta_{\max}, f)\sin(2\pi f t + \phi_0)$ using a 16-term polynomial regression calibrated against FUNAERO free-wake panel-method data.
3. **Quadratic Local Thrust Redistribution:** Weights cell-level body force density by $q_i = [(\vec{U}_{\mathrm{ref}} - \vec{U}_{\mathrm{mesh},i}) \cdot \vec{n}_{\mathrm{disk}}]^2$, shifting load toward the advancing rotor half while strictly conserving total integrated thrust $T$.

---

## Key Findings

- **Dynamic Thrust Validation:** Integrated thrust peaks at the zero-crossing of pitch displacement ($\theta \approx 0$, maximum $\dot{\theta}$) with negligible phase lag relative to FUNAERO.
- **Mean Wake Invariance:** Time-averaged centerline velocity deficit is insensitive to platform pitch across all simulated frequencies ($\mathrm{St}_p \in \{0, 0.29, 0.57, 1.50\}$) and amplitudes ($\theta_{\max} \in \{1.3^\circ, 1.9^\circ\}$), consistent with NETTUNO wind-tunnel measurements.
- **Spectral Regime Transition ($\mathrm{St}_p \approx 0.5$):** Pitching injects $6\text{–}8$ orders of magnitude more energy at $f_{\mathrm{pitch}}$ in the vertical velocity ($U_z$) PSD. Below $\mathrm{St}_p \approx 0.5$, this spectral signature persists into the far wake ($x/D = 10$); above $\mathrm{St}_p \approx 0.5$, axially compressed vortex rings are dissipated by $k$–$\varepsilon$ eddy viscosity within $x/D \le 5$.

| Sub-critical ($\mathrm{St}_p = 0.29$) | Super-critical ($\mathrm{St}_p = 1.50$) |
| :---: | :---: |
| ![Sub-critical Q-criterion](figures/Q_sheet_A1d3_F0d013.png) | ![Super-critical Q-criterion](figures/Q_sheet_A1d3_F0d066.png) |

![Computational domain and AMI setup](figures/case_schematic_total.svg)

---

## Repository Structure

```text
FOWT-LocalThrust-ADM/
├── README.md
├── .gitignore
├── 2026_EM-Aero_Yacef.pdf            # Full Master's thesis manuscript
├── src/
│   └── actuationDiskSourceBF/       # Custom OpenFOAM v2406 fvOption source code
│       ├── actuationDiskSourceBF.C
│       ├── actuationDiskSourceBF.H
│       ├── actuationDiskSourceBFTemplates.C
│       └── Make/
│           ├── files
│           └── options
├── examples/
│   └── fvOptions.example            # Example system/fvOptions dictionary
├── scripts/
│   └── diskMovementV3.py            # Generates 6-DoF motion & diskDir tables
├── figures/                         # Selected methodology & wake-analysis figures
└── summary/
    ├── FOWT_LocalThrust_ADM_Summary.tex
    └── FOWT_LocalThrust_ADM_Summary.pdf   # 2-page 2-column summary (LinkedIn / showcase)
```

---

## Building the Custom OpenFOAM Library

Source your OpenFOAM v2406 environment, then compile `libmyActuationDisk.so` into `$FOAM_USER_LIBBIN`:

```bash
cd src/actuationDiskSourceBF
wmake libso
```

Include the library in your case `system/controlDict`:

```cpp
libs ("libmyActuationDisk.so");
```

and configure `disk1` in `system/fvOptions` following [`examples/fvOptions.example`](examples/fvOptions.example). To generate the tabulated `6DoF` motion and `diskDir` time-series files for sinusoidal pitch, use [`scripts/diskMovementV3.py`](scripts/diskMovementV3.py).

---

## License

The OpenFOAM-derived C++ source files in `src/actuationDiskSourceBF/` are distributed under the **GNU General Public License v3.0 (GPL-3.0)**, consistent with OpenFOAM.
