# Installation

To work along with the tutorial, prepare the computer that will run the commands before class. You will use Git to download ASPIRE, Conda and Mamba to manage software, and Nextflow to run workflows. The last two checks on this page let you confirm that ASPIRE starts and, if you have time, process a small dataset from reads to report.

## 1. Choose the terminal where you will work

| Your computer | Where to run the tutorial |
| --- | --- |
| Linux | Open a terminal on your 64-bit Linux workstation or sign in to your Linux server. Continue to step 2. |
| Mac | Open Terminal. You can install the command-line tools locally on either an Intel or Apple Silicon Mac. For the full ASPIRE run, use a 64-bit Linux host or Linux virtual machine. ASPIRE V1 was developed and tested on Linux and its launcher uses Linux utilities such as `flock`. If you have access to a lab server, connect with `ssh your_username@your_linux_host`, substituting your login and server name. Do steps 2–5 on that host. |
| Windows | Use a Linux distribution running under Windows Subsystem for Linux 2 (WSL 2). Check the distribution first using the PowerShell instructions below. |

### Windows: check or install WSL 2

1. Open **PowerShell** from the Windows Start menu and list your installed Linux distributions.

   ```powershell
   wsl --list --verbose
   ```

   Find the distribution you intend to use, for example `Ubuntu`. A **2** in its **VERSION** column means it is ready to launch. A **Stopped** state is fine. If the version is 2, skip to instruction 3.

2. If WSL or a distribution is missing, open **PowerShell as Administrator** and install Ubuntu. This command is available on Windows 11 and on Windows 10 version 2004 (build 19041) or later.

   ```powershell
   wsl --install -d Ubuntu
   ```

   Restart Windows if prompted. If Ubuntu is already listed with version **1**, convert the existing distribution with `wsl --set-version Ubuntu 2`. Substitute its exact listed name if yours differs. Run `wsl --list --verbose` again and confirm **VERSION 2**. For older Windows builds or installation errors, follow the [Microsoft WSL installation guide](https://learn.microsoft.com/en-us/windows/wsl/install).

3. Start Ubuntu from the Start menu or run the following in PowerShell. On the first launch, choose a Linux username and password when prompted.

   ```powershell
   wsl -d Ubuntu
   ```

4. In the **Linux terminal** that opens, run the commands below. The first takes you to your Linux home directory, typically `/home/your_username`. The second should print `Linux`. Install the Linux version of Miniforge and keep your ASPIRE checkout and results in this Linux filesystem.

   ```bash
   cd ~
   uname -s
   ```

## 2. Check Conda and Mamba, or install Miniforge

In the terminal you chose above, check for **both** commands. ASPIRE uses `mamba` to create environments and `conda run` to launch its controller.

```bash
conda --version
mamba --version
```

If both print version numbers, continue to step 3. If only Conda works, use the Conda command in step 3 to install Mamba alongside the tutorial tools. For a fresh installation, Miniforge supplies both programs. [Mamba installation guide](https://mamba.readthedocs.io/en/latest/installation/mamba-installation.html)

1. Run `uname -s` and `uname -m` in your working terminal. Use the table to choose the shell installer for **that machine**. You can download it with the command in the next instruction. [Miniforge releases](https://github.com/conda-forge/miniforge/releases/latest)

   | What the commands print | Installer to download |
   | --- | --- |
   | `Linux` and `x86_64` (including x86-64 Ubuntu on WSL 2) | `Miniforge3-Linux-x86_64.sh` |
   | `Linux` and `aarch64` | `Miniforge3-Linux-aarch64.sh` |
   | `Darwin` and `arm64` (Apple Silicon) | `Miniforge3-MacOSX-arm64.sh` |
   | `Darwin` and `x86_64` (Intel Mac) | `Miniforge3-MacOSX-x86_64.sh` |

2. For example, on **x86-64 Linux or WSL 2**, run the following in your Linux terminal. For another platform, replace the filename in the first line with the one from the table.

   ```bash
   installer=Miniforge3-Linux-x86_64.sh
   curl --fail --location --output "$installer" "https://github.com/conda-forge/miniforge/releases/latest/download/$installer"
   bash "$installer"
   ```

3. Follow the installer prompts, accept an installation location under your home directory and answer **yes** when asked to initialize Conda for your shell. Close and reopen the terminal (or reconnect to your server), then repeat the two version checks above. If you installed to the default location and skipped initialization, run `~/miniforge3/bin/conda init bash` for Bash or `~/miniforge3/bin/conda init zsh` for Zsh, then open a new terminal.

## 3. Make Git and Nextflow available

Check what is already available in the shell or environment you plan to use.

```bash
git --version
nextflow -version
```

If both print versions and Conda and Mamba work, you can keep using that environment, including `base`. To install missing tools or to keep the workshop software together, create a named environment once and activate it. The command includes Python 3 for the bundled test dataset.

```bash
mamba create -n nextflow-env --override-channels -c conda-forge -c bioconda nextflow git mamba python=3.11
conda activate nextflow-env
```

If only `conda` was available in step 2, use `conda create` in place of `mamba create` in the same command, then activate the environment. When you return in a new terminal, only the activation command is needed. Verify the tools in that terminal.

```bash
conda --version
mamba --version
git --version
nextflow -version
python3 --version
```

Each command should print its version. The `nextflow` command is useful for working through standalone Nextflow examples. For ASPIRE runs, use the supplied launcher. It creates a repository-local controller with the workflow’s pinned Nextflow and Java versions and builds separate environments for individual analysis steps.

## 4. Download ASPIRE and check the launcher

In a writable directory on your **Linux execution host** (including WSL 2), check for Bash and the Linux file-locking utility. Both commands should print a path. On Ubuntu, `flock` comes with the `util-linux` package.

```bash
command -v bash
command -v flock
```

Clone ASPIRE once. If you already have a checkout, open its directory and continue with the launcher check.

```bash
git clone https://github.com/hallamlab/ASPIRE.git
cd ASPIRE
```

From the `ASPIRE` directory, record or inspect the revision and ask the launcher to list its stages.

```bash
git rev-parse --short HEAD
./run_asv_pipeline.sh --list-stages
```

The first command prints the revision you are using. The second can take time on its first invocation while Mamba builds the controller. Look for stage names such as `core:PRIMER_TRIM` and `optional:VOC_CORRELATION`. Seeing the stage list confirms that your shell can start the ASPIRE controller. This check requires no sequencing data.

## 5. Test the installation with a dataset

For an end-to-end check before class, run the bundled small fixture from the same `ASPIRE` directory.

```bash
./examples/run_quickstart.sh --output "$PWD/aspire-quickstart" --threads 4
```

Look for **All mock-run checks passed.** in `aspire-quickstart/validation.txt`. Open `aspire-quickstart/results/summary/report/ASPIRE_run_report.html` to inspect the results. Continue with the [workflow test guide](test.md), the [respiratory microbiome vignette](cami-mock.md) or [your own study](getting-started.md).

## Requirements

The first full run needs internet access to download software and configured SINA and QIIME2/SILVA references. For an offline run, prepare the package caches and local reference paths in advance. ASPIRE isolates the run’s package cache, uses strict channel priority and serializes environment creation while allowing analysis tasks to run in parallel. The default timeout for building a process environment is 900 seconds (15 minutes). Set `ASPIRE_MAMBA_BUILD_TIMEOUT` in seconds if your package source requires longer.

For the **complete mock benchmark**, provision at least **8 CPU cores, 32 GB RAM and 50 GB of free storage** on the machine executing the workflow. This space holds inputs, software environments, references, Nextflow work files and results. Under WSL 2 or in a virtual machine, check the resources available inside Linux with `nproc`, `free -h` and `df -h .`. The `core.resources.threads` setting controls per-task CPU use.

## Key Files

- `run_asv_pipeline.sh`: main wrapper for routine runs.
- `asv_pipeline.nf`: current Nextflow workflow.
- `asv_pipeline_nextflow.yml`: authoritative complete config template with every supported parameter.
- `examples/mock.local.yml`: full-module template used by the portable mock config generator.
- `examples/run_quickstart.sh`: builds the small installation fixture, runs ASPIRE and validates it.
- `examples/configure_mock_run.sh`: validates a supplied mock fixture and writes a machine-local YAML.
- `examples/validate_mock_run.sh`: validates the completed mock run against its truth contract.
- [test guide](test.md): expanded mock test instructions.
- `docs/CONFIGURATION.md`: configuration and dependency reference.
- `docs/CONFIG_PARAMETERS.md`: exhaustive key-by-key definitions and template values.
- `docs/EXPERT_GUIDE.md`: restart, cache, resource, and diagnostic guidance.
- `docs/PROCESS_REFERENCE.md`: process purpose, inputs, and published outputs.
- `docs/SPARK_FUNCTIONALITY.md`: manuscript-to-workflow functionality crosswalk.
- `processes/`: scripts and conda environment YAMLs used by individual stages.
