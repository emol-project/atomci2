# Installing ATOMCI2 (once per machine)

Tested 2026-11-22/23 on macOS 14.8 (Intel, Homebrew) and Ubuntu 22.04.

## Prerequisites

macOS:
```sh
xcode-select --install                       # clang, make, git, python3
brew install gcc openblas pkg-config         # gcc gives gfortran (and gcc-16 for OpenMP)
python3 -m pip install --user numpy scipy    # for cahf.py (or use Homebrew's python)
```
OpenBLAS is recommended. The reference `lapack` formula also works but is slow
for large CI; if both are installed, the build picks the reference BLAS.

Linux (Debian/Ubuntu):
```sh
sudo apt-get install gfortran gcc make pkg-config libopenblas-dev python3-numpy python3-scipy
```
(`liblapack-dev libblas-dev` instead of OpenBLAS also work; Fedora: `dnf` equivalents.)

## Build

In the ATOMCI2 checkout:
```sh
make && make install                         # Fortran ATOMCI, about 1–1.5 min
export ATOMCI_HOME="$PWD/local"              # make install prints the exact line
make -C c                                    # the C tools: acfs, acatsp, nfte_dump, ...
                                             # (macOS: Apple clang builds them on one thread;
                                             #  make -C c CC=gcc-16 for OpenMP)
```
Run the top-level `make` without `-j`: a parallel build can stop with `Makefile:49: all Error 2`
(seen with `make -j4` on Debian 13); the sequential build then works.

The releases up to ATOMCI2 1.1.2 need a workaround on macOS for the C tools (fixed in 1.2.0):
```sh
export PKG_CONFIG_PATH="$(brew --prefix openblas)/lib/pkgconfig:$PKG_CONFIG_PATH"
make -C hexpr-atomci CC=gcc-16 build/libhexpr_atomci.a
make -C c CC=gcc-16
unset CDPATH                                 # before running the example scripts
```

## Check

```sh
bash c/examples/run_examples.sh              # every line "ok" (about 30 s)
```
With the releases up to 1.1.2 on macOS, three outputs may show "DIFFERS" in the last
digit only (a comparison bug, fixed in 1.2.0); that is fine.

## Environment for the skill's scripts

```sh
export ATOMCI_HOME=<checkout>/local
export ACFS=<checkout>/c/build
export OMP_NUM_THREADS=<number of physical cores>   # not hyper-threads; atomci_id doctor prints it
```

## Agents in a sandbox

When the agent runs commands in a sandbox (e.g. Claude Code's), two steps usually need to run outside
it, with the user's approval: `git clone` of a repository outside the work folder, and `pip install`
(the sandbox may hide the certificate files, so pip cannot verify pypi.org). Installing numpy and scipy
into a virtual environment in the work folder (`python3 -m venv venv`) keeps everything else inside.
The builds, `doctor` and the calculations run inside the sandbox.

## Machines without network, or with a job queue

- Without network: numpy and scipy can be installed from wheels the user copies to the machine
  (`python3 -m pip install --no-index --find-links wheels --target pylib numpy scipy`), then
  `export PYTHONPATH=<dir>/pylib`. The wheels must fit the Python version and the system.
- With a queue: write each step (build, `doctor --run`, `tape` and `configs`, `run`) as a script that sets
  the environment above itself, and give the job a time limit from the estimate of `configs`. Run
  `doctor --run` through the queue too, so that the measured speed is that of the machine that computes.

## Threads and BLAS

`acfs` runs in parallel with OpenMP. A BLAS that starts threads of its own inside it (Debian/Ubuntu's
`openblas-pthread`) oversubscribes the cores and halves the speed; `atomci_id` therefore runs `acfs`
with `OPENBLAS_NUM_THREADS=1` unless you set it. Do not set `AC_TIME` for production runs: its timers
make `acfs` several times slower.
