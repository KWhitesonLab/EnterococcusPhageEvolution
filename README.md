# EnterococcusPhageEvolution
This is the data associated with our study, Accelerated evolution of Enterococcus bacteriophage cocktails 

Sage J. B. Dunham,^ Jason W. Shapiro,^ Eric D. Adams, Andrew Saghir, Katherine McCarthy, Alice Lee, Joy Suh, Ritwik Kumar, Kayla Raygoza, David T. Pride, Katrine Whiteson* 

^Co-first author: these authors contributed equally to this work  

*Corresponding Author: Department of Molecular Biology and Biochemistry, University of California, Irvine, California, USA. katrine@uci.edu 

_Disclosure: AI Assisted for code review and organization_

## Software requirements

### R packages
- gggenes
- stringr
- RColorBrewer
- dplyr
- tidyr
- ggplot2 (version 3.4 or later)
- khroma
- patchwork
- ComplexHeatmap
- data.table
- ggrastr
- openxlsx
- svglite
- rstudioapi (optional; used only when running in RStudio)

### Command-line software (for the scripts in `bash_scripts/` and the system calls in `R_scripts/`)
- R / Rscript
- BBMap (`bbduk.sh`)
- bwa
- samtools
- GATK 4 (requires Java)
- bcftools
- bedtools
- bash, with the standard utilities awk, grep, ls, cat and printf