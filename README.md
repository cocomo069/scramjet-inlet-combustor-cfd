# Mach 6 Scramjet Inlet and Combustor: Design and 2D CFD

I designed a Mach 6 mixed-compression scramjet flowpath from first principles (Oswatitsch equal-shock-strength ramps, shock-on-lip closure, Waltrup-Billig isolator sizing), checked it with a quasi-1D cycle model in MATLAB, and then solved it as a viscous RANS case in ANSYS Fluent, including a hydrogen-fuelled combustor with eddy-dissipation chemistry. The meshes come from my own MATLAB structured multiblock generator, which writes Fluent `.msh` files directly.

**Headline result: the same fixed inlet geometry gave three different flow states depending on run history: a started state, a shoulder-separated spillage state (adiabatic walls), and a fully unstarted state (300 K walls). That is unstart hysteresis in a mixed-compression inlet that violates the Kantrowitz limit.**

| Inlet schematic | Mesh | Started cold flow (Mach) | Reacting combustor (T) |
|---|---|---|---|
| ![inlet](figures/fig_inlet_schematic.png) | ![mesh](figures/fig_mesh_overview.png) | ![mach](figures/fig_cfd_mach_full.png) | ![temp](figures/fig_comb_temperature.png) |

## Design point

- Freestream Mach 6.0 at 30 km altitude.
- Two-ramp external compression plus a cowl shock, shock-on-lip closure. Ramp angles 8.04 and 9.80 degrees, cowl turn 17.84 degrees, total pressure recovery (TPR) 0.566 at a contraction ratio of 9.46.
- Waltrup-Billig isolator, sonic H2 slot injection at the isolator exit (Burrows-Kurkov style), single-sided expansion.
- Quasi-1D cycle model: 923.5 N per metre of width, Isp 2481 s at equivalence ratio phi = 0.40. Thermal choking starts at phi = 0.60.

## Results

| Case | What happened | Key numbers |
|---|---|---|
| Cold flow, adiabatic walls (medium mesh) | External shocks match theory, but a shock/boundary-layer interaction separates the flow across the shoulder | First shock angle 16.59 vs 15.77 degrees (+5.3 percent). Mass capture about 30 percent below ideal. Throat Mach 1.32 (design 2.70), TPR 0.17 (design 0.566) |
| Cold flow, 300 K walls | Thinner boundary layer, but the cooling transient expels the swallowed shock system: the inlet unstarts | Throat Mach 0.864, TPR 0.074 |
| Cold flow, started state (injector mesh) | Clean started inlet | Throat Mach 2.22, TPR 0.447 |
| Reacting, phi = 0.40 | Wall-anchored H2 diffusion flame, inlet stays started | Throat Mach 2.47, peak T 2780 K, about 70 percent combustion efficiency |
| Grid study (started state) | 99k, 163k and 253k cells | TPR 0.443, 0.447, 0.450; throat Mach 2.29, 2.22, 2.23. TPR varies by under 1.6 percent |

What it was checked against, and the limits:

- The oblique-shock and cycle numbers were re-derived in an independent Python implementation (thrust 923.2 vs 923.5 N/m, Isp 2479 vs 2481 s, the difference is input rounding). That script is not in this repository.
- The CFD external shock system was compared with the design theory (table above). The comparison tables are in `results/theory_vs_cfd*.csv`.
- There is no experimental validation of the CFD. The Burrows-Kurkov experiment is the intended validation case and has not been run.
- Combustor exit, mass-weighted: 840 K at Mach 2.90 from the CFD against 2009 K at Mach 1.64 from the quasi-1D model. The CFD flame is mixing-limited and heats only the near-wall stream, while the model assumes 90 percent heat release mixed across the whole duct.
- 2D only. The quasi-1D model uses a calorically perfect gas (gamma 1.4). Chemistry is a single-step eddy-dissipation model.
- Net mass imbalance at the end of the runs is 1.4 to 2.4 percent for the started and reacting cases and 0.7 percent for the cold-wall case. Scaled residuals plateau in a bounded oscillation (continuity about 3e-2 to 2e-1), so I judged convergence on mass balance and monitor stability, not on residual magnitude.

## What did not work

- The first cold-flow solve crashed at iteration 2729 of 5000 when a parallel worker died. I relaunched with autosave every 500 iterations and ran one solver at a time after that.
- The cold-wall restart diverged twice: once when restarted directly at a Courant number of 5, and again when I raised it from 2 to 5 after a stable start. What worked was resuming from the iteration 4000 autosave and holding the Courant number at 2 for 1600 iterations.
- The reacting case never ignited. With the eddy-dissipation products limiter, the reaction rate is exactly zero in a product-free field, so the water residual stayed at zero for 1000 iterations. I patched a 2 percent water mass fraction into the fluid zone as a numerical spark.
- A stopped combustion job left worker processes running. They finished their journal in parallel and overwrote the output files of the corrected run. I recovered the solution from the iteration 3500 autosave and switched to unique output names, with exports kept separate from solves.
- Injecting the phi = 0.4 fuel flow through the full 2.5 mm step face would need a supply pressure of only about 25 kPa, below the roughly 50 kPa duct pressure, so the jet could not enter. I redesigned it as a 0.5 mm sonic slot (supply pressure about 123 kPa) with the rest of the step as wall.
- The first design iteration, pure Oswatitsch with three equal shocks, gave a throat Mach of 1.30 and a contraction ratio of 13.1. That would thermally choke immediately, so I fixed the throat Mach after the cowl shock at 2.70 instead.
- Native CFD-Post contours failed for the 2D case after six batch attempts (the case imports as a surface-only dataset). The field figures are rendered in MATLAB from ASCII field exports instead.

## How to run

The Fluent case and data files are not in this repository: the autosave checkpoints alone were hundreds of MB. They are regenerated from the mesh generator and the journals, with ANSYS Fluent 2021 R1 (2D, double precision). The full-field ASCII exports (`*_field.csv`, 25 to 34 MB each) are also not included; the journals write them to `results/`, and the MATLAB post-processing scripts read them.

Design, cycle model and meshes (MATLAB R2026a with the Aerospace Toolbox, run from `matlab/`):

```bash
cd matlab
matlab -batch "inlet_design; offdesign_sweep; quasi1d_flowpath; trajectory_study"
matlab -batch "make_mesh; make_mesh_inj"       # writes the meshes to ../cases/mesh
```

CFD (from `cases/`, one solver at a time):

```bash
cd cases
fluent 2ddp -g -i journals/04_setup_cold_run1.jou
cfdpost -batch journals/post_cold_pressure_contour_final.cse     # needs a solved case in fluent/
```

The journals are numbered in the order they were run, including the resumed and retried solves after the crashes and divergences listed above. The autosave file names they read (for example `comb_autosave-1.cas.h5`) are written by earlier journals through `/file/auto-save/root-name`, and the numeric suffix depends on the run history. I checked that every mesh, case and data file a journal reads is either in the repository, generated by the MATLAB scripts, or written by an earlier journal. I have not re-run Fluent in this layout.

## Repository layout

| Path | Contents |
|---|---|
| `matlab/` | Inlet design, off-design sweep, quasi-1D cycle model, trajectory study, mesh generators, post-processing, and the small `.mat` and `.csv` outputs |
| `cases/geometry/` | Flowpath polylines written by `inlet_design.m` |
| `cases/mesh/` | The coarse mesh and a small test box. Medium, fine and injector meshes come from `make_mesh.m` and `make_mesh_inj.m` |
| `cases/journals/` | Fluent journals (`.jou`) and CFD-Post sessions (`.cse`) |
| `cases/fluent/` | Empty. Fluent writes its case, data and autosave files here (ignored by git) |
| `results/` | Wall pressure, mass flux, Mach and TPR at the throat, species outputs, mesh study, theory comparison |
| `figures/` | Report and analysis figures, with ParaView renders in `figures/paraview/` (ParaView state files not included) |
| `animations/` | Shock structure and thermal choking (MP4) |
| `report/` | Full report (PDF) |

## Tools

MATLAB R2026a (Aerospace Toolbox). ANSYS Fluent and CFD-Post 2021 R1: density-based implicit solver, SST k-omega, species transport with eddy dissipation for the reacting case. ParaView for the renders in `figures/paraview/`.

## Reference literature

Oswatitsch (equal shock strength inlet theory); Heiser and Pratt, *Hypersonic Airbreathing Propulsion*; Waltrup and Billig (isolator shock-train correlation); Burrows and Kurkov (NASA sonic H2 wall-slot combustion experiment); Trexler and Souders and the NASA 6X inlet study (NTRS 19750022091, NASA TM 2012-217761) for the mixed-compression, shock-on-lip inlet philosophy. Full citations are in the report.

## License

MIT, see `LICENSE`. The report PDF and its figures stay with the author.
