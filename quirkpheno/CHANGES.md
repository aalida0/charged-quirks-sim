# Changes with respect to QuirkPheno

Source: https://github.com/tvami/QuirkPheno at commit `d91cb27` (T. A. Vámi, Apache-2.0, `LICENSE` and `NOTICE` kept unchanged). Only the files needed to build `quirkcore` and `quirksim` are included.
Modified files carry a one-line notice at the top. Changes (A. Alida, 2026):

- `QuirkDecay.{h,cc}` (new): decay of the charged quirk (17) to the neutral quirk (18) plus visible products, from a decay table, with the string state handed to the daughter.
- `QuirkPhysics`, `QuirkTransportation`, `QuirkInfracolorForce`, `QuirkConfig`, `QuirkMessenger`, `QuirkWatcher`: registration of the process, hazard-based decay length (memoryless re-sampling), string handover, macro commands `/quirk/decayCtau`, `/quirk/decayDelta`, `/quirk/decayTable`.
- `quirksim/Actions`, `PrimaryGenerator`: decay and proper-time hazard columns in the output tree (`dec_*`, `q_tauT`, `q_tauG`, `q_tauH`), final-state ids 17 / 18 from HepMC3.

`charged-quirk.patch` is the full diff against `d91cb27` (`diff -ru` of the included files).
