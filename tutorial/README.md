# Tutorial for getting started with Crest conformer sampling jobs

The following will take you through running and interpreting your first conformer search run with Crest and a slurm backend. Before starting, ensure you have set your conda environment (tutorial included in the main README) and placed the 'conftainer.sif' file (on our Teams) in your home directory.

## Generating .xyz input files

There are multiple ways to do this, but I prefer to do so with SMILES codes. I have included a script that will convert SMILES to xyz files. Use it like so:

```bash
python scripts/smiles_to_xyz.py "CCO" ethanol.xyz
```

You can obtain SMILES codes from a number of sources, such as ChemDraw (select structure, then edit -> copy as -> SMILES), pubchem, obenbabel web version, or any number of other  SMILES generators.

## Setting up the slurm input file

Open the crest_input.sh file in the working directory. At the top, you will see typical sbatch parameters such as number of cpus and account. Edit these as necessary. Next, find the input section:

```bash
# -----------------------------------------------------------------------
# IMPORTANT: Set input .xyz file path
# -----------------------------------------------------------------------

INPUT=~/Crest_HK/tutorial/ethanol.xyz
```

Always specify the full path when setting the input file.

Next, find the charge and unpaired electron section:

```bash
# -----------------------------------------------------------------------
# IMPORTANT: Set charge and unpaired electrons
# -----------------------------------------------------------------------

CHARGE=0
UHF=0
```

See the main README for the overview of this section. In general, it is the same as a gaussian input file. For this example we will keep them both set to 0. Next, find the xtb and crest level section:

```bash
# -----------------------------------------------------------------------
# IMPORTANT: Set solvation and any other additional keywords you'd like
# -----------------------------------------------------------------------

CREST_LEVEL="--gfn2 --gbsa h2o"

# Keep the same as crest level
XTB_LEVEL="--gfn2 --gbsa h2o"
```

This is where you can adjust solvation xtb/crest keywords. For an overview of the possible keywords, visit the crest documentation (linked in main README). For now, we'll stick to gfn2 with water solvation.

DO NOT EDIT ANYTHING PAST THE KEYWORDS LINE! UNLESS YOU'RE CONFIDENT!

## Running the job and analyzing the data

Run the xtb optimization and conformer sampling with:

```bash
sbatch crest_input.sh
```

This will print a job ID and send the job to the cluster backend, which you can check with: 

```bash
squeue --me
```

Check the stdout and stderr files for information on how the run is going/went. If you see things like 'terminated normally', you're in good shape. Next, we'll process the conformer data. You will see many files in your ethanol directory. The ones we care about are:

```text
ethanol/
├── ethanol_crest.out
├── crest_best.xyz
├── crest_conformers.xyz
├── crest_rotamers.xyz
```

These will contain all the information we need about the conformers and rotamers and their energies. I've compiled an executable python script to streamline data processing, select best conformers, show ensemble energies, and generate plots. Run it with:

```bash
python analyze_crest.py /path/to/ethanol/ --outdir ethanol_processed
```

There are a number of arguments you can include when running this script. Check the file description for more info. This will generate a few things by default:

```text
ethanol_processed/
├── crest_analysis_summary.csv
├── crest_conformer_energies.csv
├── top_10_conformers.xyz
├── plots
```

top_10_conformers.xyz is what we care about most. From here, you can run the next helper script xyz_to_gjf.py to convert them all to gaussian input files that you can run opt+freq calculations on. You can specify the number of top conformers to print with a command line argument. Run the multi-xyz version of the script with:

```bash
python scripts/xyz_to_gjf.py top_10_conformers.xyz --multi --outdir g16inputs
```

This will write the top conformers in your list to individual gjf files. They are immediately ready to run on the cluster with no additional setup necessary. To specify the level of theory, use the --route argument. By default, it is set to HF/3-21G. If, for example, you wanted to run them all with opt+freq with the M06-2X functional, diffuse functions on all atoms, specific polarization functions, and grid specifications, use this as your input:

```bash
python scripts/xyz_to_gjf.py top_10_conformers.xyz --mult --outdir g16inputs --route "opt freq m062x/6-311++G(d,p) int=grid=ultrafine"
```

From here I like to copy all the file names to my clipboard and prepare the submission commands together. If there's interest, I can write a simple slurm submission script for submitting all files in a given directory to gaussian, just let me know.

# Thats it!

I hope you found this informative. If you have any feedback for me, please send it along- I'm always looking to improve. Happy sampling!