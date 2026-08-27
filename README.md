# Multi-FASTA DNA Analyzer

A Python tool that batch-processes multiple DNA FASTA files and generates a full comparative analysis report.

## Features
- Reads any number of `.fasta` / `.fa` / `.fas` files from an input folder
- Per-sequence stats: A/T/G/C count & %, GC%, AT%, GC/AT ratio, purine/pyrimidine content, nucleotide entropy, molecular weight
- Codon usage analysis: codon frequency, most frequent codon, stop codon counts
- All-vs-all pairwise global alignment (Biopython) with similarity %, matches, mismatches, and gaps
- Consensus sequence generation and variable-position detection
- Auto-generated visualizations: similarity heatmap, GC% chart, sequence length chart, codon usage chart
- Exports results to CSV and a combined Excel workbook

## Tech Stack
Python, Biopython, pandas, matplotlib, seaborn, openpyxl

## How to Run
1. Install dependencies:
