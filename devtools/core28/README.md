# Core28 restart fixes

I made three changes on `core28-restart-fixes`, based on OpenMM 8.3.1.

1. **Barostat state.** Checkpoints omitted the pressure-move schedule, proposal scale, and acceptance history. I added save and restore support for all four standard Monte Carlo barostats so the next pressure move uses the saved state. It is enabled by default in this build. Set `OPENMM_CORE28_BAROSTAT_CHECKPOINT=0` to opt out. [OpenMM #2202](https://github.com/openmm/openmm/issues/2202)
2. **Neighbor lists and atom reordering.** The uninterrupted run could reuse a neighbor list while the resumed run rebuilt it. A queued atom reorder could also be lost. I adapted the proposed reset for CUDA, HIP, and OpenCL and **preserved** queued reorder timing using the existing checkpoint format. [OpenMM #5493](https://github.com/openmm/openmm/issues/5493)
3. **Deterministic CUDA forces.** The default CUDA settings allow small rounding differences between runs. I enabled `DeterministicForces` by default so both paths use the same deterministic force calculation.

With all three fixes active, I got a **1:1 match** on the tested Core28 work unit. The uninterrupted run and the run resumed from a fresh 25,000-step checkpoint produced byte-identical XTC output through step 30,000.

On my RTX 5090, I timed one 5,000-step frame per setting on the same work unit and checkpoint, offline in mixed precision. With deterministic forces off it took **271.38 s**. With them on it took **271.72 s**. The difference was negligible in this test (+0.13%, below the timing resolution). Given that result, I recommend enabling deterministic forces for reproducible science.
