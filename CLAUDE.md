# ISETBioCSFGenerator: notes for Claude

## Open work

### Photocurrent noise is not reproducible (found 2026-12-22)

`computeFunctions/noisyInstances/nreNoisyInstancesPhotocurrentNoise.m` draws its
noise by calling `osAddNoise` inside a `parfor` loop over cones. Parallel workers
use their own random number streams, so the `rngSeed` key/value and the client
rng state do not control the noise. Thresholds computed with
`'whichNoisyInstanceNre', 'Photocurrent'` therefore differ from run to run.

Evidence: two identical runs of the second call in
`tutorials/t_spatialCSFCMosaicEyeMovementsPhotocurrent.m` on 2026-12-22 gave
`[0.0257 0.0530 0.1550 0.5346]` and `[0.0196 0.0521 0.1380 0.5609]`, while the
first call in that tutorial (Gaussian noise) reproduced exactly. The `parfor`
explanation comes from reading the code and has not been confirmed by experiment.

TODO:

- Control the noise inside the `parfor` loop so that it is reproducible given the
  rng seed. David has raised this with Nicolas.
- Then restore the validation check on the second call in
  `t_spatialCSFCMosaicEyeMovementsPhotocurrent.m`. It was removed on 2026-12-22
  and the tutorial has a dated comment recording the old stored values.
- Expect that the fix may shift other stored validation thresholds. Changing how
  the noise is seeded can change the sequence of random draws elsewhere in a
  run, so calls that pass today could fail the 1% check afterwards. After the
  fix, rerun all the tutorials and examples and update any stored values that
  moved. That is easy to mop up, but it may be needed.

Remove this section once both are done.
