#!/bin/bash
# Developed for CycleViz 0.2.1

source ~/.zshrc
conda activate cycleviz

SAMPLE=BS_S4CG60MW
CV_SRC=$HOME/software/CycleViz

CYCLES="../../../data/source/AmpliconArchitect/CBTN-X01/CBTN-X01-rename/PT_MTVXXQTG/BS_S4CG60MW/PT_MTVXXQTG-BS_S4CG60MW_amplicon1_cycles.txt"
GRAPH="../../../data/source/AmpliconArchitect/CBTN-X01/CBTN-X01-rename/PT_MTVXXQTG/BS_S4CG60MW/PT_MTVXXQTG-BS_S4CG60MW_amplicon1_graph.txt"
CYCLE=1

$CV_SRC/CycleViz.py --cycles_file $CYCLES --cycle $CYCLE --graph $GRAPH \
        --ref GRCh38 --figure_size_style small --outname $SAMPLE \
	--gene_highlight_list NTN1 GAS7

