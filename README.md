# charged-quirks-sim

Simulation chain for SU(2)-multiplet quirks (infracolor) whose charged component decays, Q⁺ → Q⁰ + soft π/ℓ, with the string still attached:
terminating non-helical tracks, recasts of the ATLAS disappearing-track and monojet searches, using public information only.
Doublet and triplet signals come from two FeynRules NLO-QCD UFO models (`models/`).

**Based on the public QuirkPheno code** (github.com/tvami/QuirkPheno, Apache-2.0, pinned commit `d91cb27`): the Geant4 quirk transport is
QuirkPheno with our changes (decay of the charged quirk with string handover to the neutral one, proper-time hazard columns in the output tree,
ids 17 charged / 18 neutral). The sources needed to build it are included in `quirkpheno/` with the upstream `LICENSE` and `NOTICE`, a notice in each modified file,
`CHANGES.md` and the full diff `charged-quirk.patch`; they stay Apache-2.0. Please cite

> T. A. Vámi, *Constraints on quirks from a Geant4-based reinterpretation of the CMS search for heavy stable charged particles*, arXiv:2611.10273.

Everything else here (decay inputs, sample preparation, recasts) is new code.

## Layout

| Directory | Content |
|---|---|
| `models/` | `DiracDoubletEW_FR_NLO_UFO`, `DiracTripletEW_FR_NLO_UFO` (FeynRules + NLOCT, QCD counterterms, 5F massless, Cabibbo angle kept) |
| `quirkpheno/` | QuirkPheno `d91cb27` sources (`quirkcore`, `quirksim`) with our changes, `CHANGES.md`, `charged-quirk.patch` (diff against upstream) |
| `decay/` | `ctau.py` (one-loop mass splitting, exclusive decay widths), `make_tables.py` (writes the transport inputs) |
| `data/` | `ms_params.txt` (Δm, cτ per mass and multiplet), `tab_<rep>_M<M>.txt` (decay tables), `ufo_sigma_K.csv` (σ_LO, σ_NLO-QCD, K) |
| `xsec/` | `ufo_xsec.sh`: LO and fixed-order NLO cross section of one channel, appends to `ufo_sigma_K.csv` |
| `prep/` | `ufo_hepmc.py` (model-id HepMC3 → transport ids, recoil filter, σ/N log), `jetmet.py` (anti-kT 0.4 jets, MET), `hepmc2to3.py` (HepMC2 → Asciiv3), `slim.py` (keeps only what transport reads: quirks, vertex, σ) |
| `transport/` | `run.sh`: patched Geant4 transport for a list of Λ |
| `analysis/` | `dt_recast.py`, `pilot.py` (non-helicity), `monojet.py`, `common.py` |
| `tests/` | `closure.py` (σ, ids, decays per event, lifetime inputs); `prep/ufo_hepmc.py --test` is the converter self-test |
| `cards/` | `atlas_like.card`: ATLAS-like tracker for the transport |

Channels: `dy` (Q⁺Q⁻), `w` (Q Q̄⁰ via W*), `nn` (doublet Q⁰Q̄⁰ via Z, monojet only, no transport needed). Multiplets: `doublet`, `triplet`.

## Requirements

- Geant4 11.4.1 (`geant4-config`), HepMC3, Pythia8 (`pythia8-config`), CMake; LCG_110 or a conda-forge equivalent.
- Python 3 with `numpy` and `uproot`; MadGraph5_aMC@NLO 3.x for `xsec/` and for generating events (the signal generation itself is not part of this repo).
- ATLAS maps `DisappearingTrack2018-EfficiencyMaps.root` (HEPData of ATLAS-SUSY-2018-19, as packaged in llprecasting/recastingCodes); not redistributed here.

## Build

```
cmake -S quirkpheno -B build && cmake --build build -j4        # quirkcore, quirksim, quirkgen
```

`transport/run.sh` finds the build in `build/` (override with `QSIM=<build dir>`).

## Run (one multiplet, one mass; example triplet, M = 500 GeV)

Input: showered HepMC3 (Asciiv3), unit weights, any mix of channels, with the quirks as final-state particles with the model ids (or the generation ids 9900802/812 doublet,
9900822/832/842 triplet) and mass M, and the post-matching `GenCrossSection` in pb (otherwise pass `--sigma-pb`). The converter splits the events by the final-state pair and writes
σ_channel = σ_total × N_channel/N_total; its log compares each σ with the LO 0-jet value as a sanity check. Ours: MG5_aMC LO, MLM-matched 0+1 jets, 13 TeV, Pythia8 showers.

```
S=samples/M500/triplet; mkdir -p $S                                          # sample layout <base>/M<M>/<rep>/
prep/ufo_hepmc.py 500 $S raw_*.hepmc3.gz                                    # per channel (dy, w, nn): remap ids, pair pT > 180 GeV and eta cut, rec_<ch>.{hepmc3,log}
for c in dy w nn; do [ -f $S/rec_$c.hepmc3 ] && prep/jetmet.py $S/rec_$c.hepmc3 $S/jm3_$c.npz; done
transport/run.sh samples triplet dy 500 "30 100 300 1000"   # Λ in eV
analysis/dt_recast.py samples triplet $ATLAS_DATA out/dt.csv --M 500
analysis/pilot.py     samples triplet $ATLAS_DATA out/pilot.csv --M 500
analysis/monojet.py   samples out/mj.csv --M 500
tests/closure.py samples triplet 500
```

Cross sections: each channel is normalised to σ_NLO-QCD from `data/ufo_sigma_K.csv` (log-linear in M, triplet ×2); the sample only supplies the shape and acceptance. The generated σ is not used, because it depends on the PDF set (the AF samples, lhaid 331700, come out ≈ 1.2× the `nn23lo1` σ_LO of the table; matching does not change it).
`data/` is regenerated with `decay/make_tables.py <dir>` and `xsec/ufo_xsec.sh <rep> <ch> <M>`.

## Open questions

- The earlier quirk chain fell ~25% short of the official ATLAS wino limit (631 vs 649 GeV at 0.19 ns). Same selection code at M = 500 GeV: MG5 UFO + Pythia8 quirk events and Pythia-SUSY winos agree (DY 1.94e-3 vs 1.95e-3 per generated event, W 0.88e-3 vs 1.02e-3 ± ~10%); Geant4 and straight-line decay radii agree within ~1σ (10–20%); NLO vs NLO+NLL is 3–7%. The cause is not pinned down: the old ratio quirk/wino chain was 1.06 at 500 and 0.80 at 750 GeV, not yet reproduced with the new samples (only M = 500 tested).
- K-factors are NLO-QCD only, without NLL resummation (about 3–7% below the public NLO+NLL wino table); the 2 TeV point agrees within the public uncertainty.
- Jets and MET are generator-level with a parametrised smearing (no Delphes): the monojet cutflow is not yet closed against the public ATLAS cutflows and MET variations are not yet propagated.
- Disappearing-track recast: q/pT smearing binned in pT as in the ATLAS paper (the public recast code takes the first bin, which puts the wino limit ~50 GeV below the official contour); the string bending is taken from Geant4 hits, not from a reconstructed track; no fakes, backgrounds or ATLAS non-helicity veto efficiency.
- The doublet decays at cτ of a few mm, where the public tracklet map is zero: its disappearing-track yield is 0 and its reach comes from other signatures.
- Mass splitting and widths use the one-loop splitting at finite M and exclusive static-source channels; the sensitivity to this input is not quantified.
- The recoil filter (pair pT > 180 GeV) limits the monojet recast to MET ≥ 250 GeV; its kept fraction has not been compared with an independent sample.
- The (Λ, Δm, representation) coverage map on the new samples and the non-helical-track backgrounds are still to be done.
- Licence of the new code is not yet chosen (the vendored QuirkPheno sources stay Apache-2.0).
