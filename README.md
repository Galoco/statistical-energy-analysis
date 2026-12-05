# Statistical Energy Analysis of a three-subsystem structure

An SEA model, written from scratch in MATLAB, that predicts how vibrational energy spreads along a chain of three coupled aluminium subsystems from 100 Hz to 20 kHz, for longitudinal and for bending waves.

![Normalised modal energy Eᵢ/nᵢ of the three subsystems, bending waves, power injected in subsystem 1](docs/img/bend_E_n.png)

| | |
|---|---|
| **Date** | February – March 2026 (report on 4 Mar 2026) |
| **Course** | MOS 1.2 Air and Ground Transportation Noise, BE Statistical Energy Analysis, École Centrale de Lyon (MSc in Acoustics) |
| **Type** | Design study (pair) |
| **Authors** | Andrea Sansoni, Galileo Cofone Polack |
| **Teacher** | Mohammed Ichchou |

## Academic objective

Apply SEA, a vibro-acoustic method for the mid-to-high frequency range, to a one-dimensional built-up structure. The aim is to understand how the injected power, the coupling loss factors (CLF) and the internal loss factors (ILF) set the energy of each subsystem.

## What was done

- **Model.** Three aluminium subsystems in series (L = 8, 12, 8 m; A = 0.1, 0.2, 0.1 m²). The steady-state SEA power balance *A · E · ω = P_inj* is written in terms of modal energies *Eᵢ/nᵢ* and solved band by band in third octaves from 100 Hz to 20 kHz.
- **Coupling.** Transmission coefficients across each junction come from the impedance mismatch between subsystems (longitudinal case) or from a spring–damper joint model (bending case). They are then mapped to coupling loss factors; a test version of the script also checks reciprocity (*n₁η₁₂ = n₂η₂₁*).
- **Two wave types.**
  - Longitudinal waves: non-dispersive, frequency-independent impedances.
  - Bending waves: dispersive, frequency-dependent transmission.
- **Studies.**
  - Three excitation cases, with power injected in subsystem 1, 2 or 3.
  - Sensitivity to the internal loss factor and to the injection point.
  - An analysis of how the coupling loss factors evolve with frequency.

**Main findings.**
- The excited subsystem always has the highest modal energy, and the energy decreases across each junction. With excitation in the middle, the two outer subsystems respond identically, as the symmetry predicts.
- With the same matrix structure, longitudinal and bending models behave very differently in frequency. Longitudinal coupling is set by impedance mismatch and evolves smoothly. Bending transmission depends on the dynamics of the joint, so the energy drops much faster at high frequency.

| Longitudinal waves | Bending waves: sensitivity to the loss factor |
|---|---|
| ![](docs/img/long_E_n.png) | ![](docs/img/bend_sens_eta_c.png) |

The derivation and the full discussion are in the report: [docs/report-en.pdf](docs/report-en.pdf).

## Repository layout

```
src/sea.m                       main script: geometry, materials, bands, SEA solve, figures
src/tau_joint_springdashpot.m   transmission coefficient of a spring–damper joint
docs/                           report and figures
```

Run `src/sea.m` in MATLAB.

## Private materials

Some material stays in a private companion repository (`statistical-energy-analysis-private`):

```
statistical-energy-analysis-private/
├── borradores/          earlier versions and checks (reciprocity tests, alternative solver)
├── todas-las-figuras/   every figure of the study
└── terceros/            SEAlab v0.1 and other third-party documents given with the course
```

The drafts and figures can be requested by email: **gcofone@fi.uba.ar**. Third-party material is not shared.

## About this repository

Claude (Anthropic's AI assistant) may appear in this repository's contributor list because it was used in 2026 to organize the files and prepare them for GitHub. The project work itself was done by the authors listed above.
