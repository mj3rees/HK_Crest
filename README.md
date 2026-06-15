# CREST/xTB Apptainer Workflow Notes

This directory is intended to hold a small CREST/xTB workflow built around an Apptainer image named `conftainer.sif`. The basic idea is:

1. Start from a reasonable 3D structure in XYZ format.
2. Optimize that structure with xTB.
3. Run CREST conformational sampling at the same level of theory.
4. Analyze the resulting conformer ensemble with `analyze_crest.py`.

The default examples below use GFN2-xTB with GBSA water, matching the simple CREST example workflow:

```bash
xtb struc.xyz --gfn 2 --gbsa h2o --opt
crest xtbopt.xyz --gfn2 --gbsa h2o -T 4
```

If you'd like to perform your sampling in gas-phase, simply omit the --gbsa argument.

```bash
xtb struc.xyz --gfn 2 --opt
crest xtbopt.xyz --gfn2 -T 4
```

## Files

Expected files:

```text
conftainer.sif          Apptainer image containing crest and xtb
crest_input.sh          Slurm submission script for the cluster
analyze_crest.py        Python script for summarizing CREST output
struc.xyz               Starting structure supplied by the user
```

The names are not special except where they are referenced in the scripts. If you rename the container or input structure, update the corresponding variables in the Slurm script.

## Quick test of the container

Before submitting a job, check that the image works:

```bash
apptainer exec conftainer.sif crest --version
apptainer exec conftainer.sif xtb --version
```

If those commands fail, fix the container or path before running a production calculation.

## Preparing an XYZ input file

An XYZ file is plain text. The first line is the number of atoms. The second line is a comment. The remaining lines are element symbols and Cartesian coordinates in Angstrom.

Example for water:

```text
3
water example
O   0.000000   0.000000   0.000000
H   0.758602   0.000000   0.504284
H  -0.758602   0.000000   0.504284
```

Important points:

- The XYZ file does not reliably store charge or spin state. Set those in the submission script.
- Start from a chemically sensible 3D structure. Bad bond lengths or missing hydrogens can cause failed optimizations or meaningless conformer searches. I'd recommend generating a .xyz from a SMILES code, or from a cleaned structure you obtain from gaussview additional examples are listed below.
- For flexible molecules, make sure the initial structure has the intended protonation state and stereochemistry. You can also perform protonation site calculations with Crest if you are unsure.
- If the molecule has multiple disconnected fragments, check whether that is intended. CREST can sample complexes, but loose fragments may cause innacurate results.

Common ways to make an XYZ file:

I have included a simple smiles to xyz file generator 

### Open Babel

From an SDF or MOL file (likely from gaussview):

```bash
apptainer exec conftainer.sif obabel input.sdf -O struc.xyz --gen3d
```

From a SMILES string:

```bash
apptainer exec conftainer.sif obabel -:"CCO" -O ethanol.xyz --gen3d
```

Check the result in a viewer before using it. Do not assume a generated 3D structure has the protonation state, tautomer, or stereochemistry you wanted. There are a number of free websites that generate .xyz files from SMILES codes as well. Simply look up: "SMILES to .xyz"

## Charge and unpaired electrons

There is a block at the top of crest_input.sh for you to change charge and UHF. Ensure you keep it consistent with what your input file expects.

For neutral closed-shell molecules, use:

```bash
CHARGE=0
UHF=0
```

For a cation:

```bash
CHARGE=1
UHF=0
```

For an anion:

```bash
CHARGE=-1
UHF=0
```

For a doublet radical:

```bash
CHARGE=0
UHF=1
```

For a radical cation:

```bash
CHARGE=1
UHF=1
```

`UHF` is the number of unpaired electrons, not the spin multiplicity. For example, a doublet radical has one unpaired electron, so `UHF=1`. A triplet diradical usually has two unpaired electrons, so `UHF=2`.

## Slurm settings to edit

In `crest_input.sh`, edit at least these lines:

```bash
INPUT=struc.xyz  # This should include the full path to your input file.
CONTAINER=conftainer.sif  # I recommend keeping your container in your home directory and setting this to ~/conftainer.sif
CHARGE=0
UHF=0
```

Submit the job with:

```bash
sbatch crest_input.sh
```

Do not run the Slurm script with `bash crest_input.sh` unless you are intentionally testing outside Slurm. Slurm environment variables will not be set in a normal shell.

## Expected CREST output

The most useful output files are usually:

```text
crest.out               Main CREST log
crest_conformers.xyz    Unique conformer ensemble
crest_rotamers.xyz      Conformer/rotamer ensemble, if written
xtbopt.xyz              xTB optimized geometry from the pre-optimization
optimized.xyz           Copy of the structure used to start CREST
```

`crest_conformers.xyz` is normally the file to use for downstream analysis.

## Analyzing CREST output

Before you run the python script, make sure you set your conda env with the included environment.yml:

```bash
module load anaconda                 # Every time you login
conda env create -f environment.yml  # Only once
conda activate crest-analysis        # Every time you login
```

Run the data processing script after the CREST job finishes:

```bash
python analyze_crest.py /path/to/outdir
```

This writes results to `crest_analysis/` or the specified --outdir when running the command:

```text
crest_analysis_summary.csv       One-line summary per CREST run
crest_conformer_energies.csv     Energy, relative energy, and Boltzmann weight per conformer
top_10_conformers.xyz            Lowest-energy conformers as a multi-XYZ file
crest_energy_ranking.png         Relative energy versus conformer rank
crest_boltzmann_weights.png      Boltzmann weights versus conformer rank
```

Arg examples:

Analyze several run directories:

```bash
python analyze_crest.py run_001 run_002 run_003
```

Search recursively below the current directory:

```bash
python analyze_crest.py . --recursive
```

Use the rotamer ensemble instead of the conformer ensemble:

```bash
python analyze_crest.py . --ensemble crest_rotamers.xyz
```

Change the temperature used for Boltzmann weights:

```bash
python analyze_crest.py . --temperature 310.15
```

Write the lowest 25 conformers:

```bash
python analyze_crest.py . --top 25
```

If the energy unit is not detected correctly, specify it:

```bash
python analyze_crest.py . --energy-unit hartree
```

For normal CREST/xTB multi-XYZ files, `hartree` is usually the right choice when the comment lines contain absolute electronic energies.

## Interpreting the analysis

The analyzer reports relative energies in kcal/mol. The lowest conformer is set to 0.0 kcal/mol. Boltzmann weights are computed from the relative energies at the requested temperature.

After you've obtained the top conformers, ensure you re-run them at a higher level of theory to determine the local minima

## Basic troubleshooting

### `crest_conformers.xyz` is missing

Check `crest.out` and the Slurm error file. Common causes are bad input geometry, wrong charge/spin state, not enough wall time, or a container path problem.

### The script reports no energies

Open `crest_conformers.xyz` and inspect the comment lines. The analyzer expects an energy in each comment line or a usable `crest.energies` file. If your CREST version writes a different format, keep the output files and adjust the parser rather than editing the data manually.

### The molecule changes bonding during sampling

Check the starting structure, protonation state, and charge. For reactive or weakly bound systems, CREST may explore structures that are not part of the intended conformer space. Constraints may be needed for special cases.

### A radical or ion gives odd results

Make sure both the optimization and CREST run used the same `CHARGE` and `UHF` settings. A common mistake is treating `UHF` as multiplicity. It is not; it is the number of unpaired electrons.

## Minimal production checklist

Before submitting many jobs, check the following:

- The input XYZ opens correctly in a molecular viewer.
- Hydrogens, charge, and radical state are correct.
- `apptainer exec conftainer.sif crest --version` works.
- `apptainer exec conftainer.sif xtb --version` works.
- A short test job completes and writes `crest_conformers.xyz`.
- The analyzer runs cleanly on the test output.

Remember you can always check your stdout and sterr if you are unsure why your job failed.