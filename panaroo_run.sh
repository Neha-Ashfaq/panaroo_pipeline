# ACTIVATE THE CONDA ENVIRONMENT AND INSTALL PANTAROO
conda activate panaroo
mkdir results
panaroo -i /prokka_output*.gff -o results --clean-mode strict --remove-invalid-genes

conda create -n prokka bioconda::prokka
conda activate prokka
prokka --version

# I USED THIS COMMAND TO INSTALL PROKKA BECAUSE THE ABOVE COMMAND GAVE ME AN OLDER VERSION OF PROKKA
mamba create -n prokka -c conda-forge -c bioconda prokka=1.15.6
conda activate prokka
prokka --version
