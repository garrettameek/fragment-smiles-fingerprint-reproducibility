# Environments and run time

`run_all.sh` builds one environment per RDKit release (Python 3.11.15, NumPy 1.26.4, SciPy 1.13.1,
mhfp 1.9.6, mapchiral 0.0.7), each installed from its file in `environments/`, downloads MAP4's source at a pinned commit, clones the
benchmarking platform at a pinned commit, and runs the nineteen steps listed in README.md. Two complete runs took
247 and 252 minutes on a Xeon E5-2690 v4 (Ubuntu 24.04, x86_64) under a 30 GB memory limit. In the
second, the largest process reached 5,156,420 kB of resident memory (about 5 GB). Expect a few gigabytes under `build/`.

Step 0 builds every environment, one per file in `environments/`. The eight main RDKit releases
are 2022.09.5, 2023.09.6, 2024.09.6, 2025.03.6, 2025.09.3, 2025.09.4, 2025.09.6 and 2026.03.6.
Ten more locate changes or test the two latest releases: 2024.09.2 and 2024.09.3 (steps 7 and 12),
2025.09.5 and 2026.03.1 to 2026.03.5 (steps 11 and 13), and 2026.09.2 and 2026.09.3 (steps 16 and 18). The
2025.09.3 environment also holds scikit-learn 1.5.2, for the model test, and the 2025.09.4
environment matplotlib 3.9.2, for the figures. `env_test.txt` holds only pytest 9.2.0 and its
dependencies, for step 18.

The files in `environments/` were written with `uv pip freeze` after a complete run on Ubuntu 24.04
(x86_64), so they fix the dependencies of the packages above as well. `requirements.txt` in the repository root is separate from these: it is a default environment for the
examples in README.md, and `run_all.sh` does not read it. To change an environment,
install into it and rewrite its file:

    uv pip freeze --python build/env_2025.9.4/bin/python > environments/env_2025.9.4.txt
