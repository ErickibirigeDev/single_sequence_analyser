# Single Sequence Analyser

A beginner-friendly Python bioinformatics tool for 
analysing a single DNA sequence from a FASTA file. 
It is designed for people learning Python programming and 
the fundamentals of bioinformatics.

## Features

- Reads a single-record FASTA file.
- Validates DNA sequences containing only A, C, G and T.
- Counts individual nucleotide bases.
- Calculates GC content and AT content (AT = 100% − GC).
- Classifies GC content as Low, Moderate or High.
- Generates a formatted sequence analysis report.
- Displays a reverse complement preview of the first 50 bases.

## Requirements

- Python 3.9 or newer (tested on Python 3.14.2). 
Version 3.9 is the minimum because the code uses built-in
generic type hints such as `tuple[str, str]`.
- No external Python libraries required.

## Quick Start

### Step 1: Get the project

Clone the repository:

```bash
git clone https://github.com/ErickibirigeDev/single_sequence_analyser
```

Alternatively, download the repository as a ZIP file and extract it.

### Step 2: Open the project folder

Open a terminal in the project folder.

- If you cloned the repository, run `cd single_sequence_analyser`.
- If you downloaded the ZIP, open the extracted folder (it may be named like `single_sequence_analyser-main`).

### Step 3: Run the analyser

```bash
python sequence_analyser.py data/sample.fasta
```

The analyser processes the FASTA file and prints a formatted report in your terminal.

## Example Output

Output for `data/sample.fasta`:

```text
==============================
DNA SEQUENCE ANALYSIS REPORT
==============================
Header : sample_sequence Example synthetic DNA sequence for testing
Length : 249 bp

Base composition
 A : 69 (27.71%)
 G : 70 (28.11%)
 C : 55 (22.09%)
 T : 55 (22.09%)

GC content : 50.20%
AT content : 49.80%
GC class   : Moderate GC content
Note: classification uses a rough 40% / 60% convention.

Reverse complement (first 50 of 249 bases):
GATCGTCCATCTGGGTCACTGTGCAACGTGTCACGCGCCTGTTCAATCTG
```

## Input Format

The analyser accepts FASTA files containing exactly one DNA sequence. 
A valid file contains:

- One header line beginning with `>`.
- One or more sequence lines containing only A, C, G and T.
- Lowercase letters (acgt) are accepted and converted to uppercase.
  Spaces inside a sequence line are removed.

Example:

```text
>Sample_DNA_Sequence
ATGCGTACGTAGCTAGCTAG
GCTAGCTAGCATCGATCGTA
```

## GC Content Classification

Classification               GC content 

 Low                           Below 40% 
 Moderate                      40% to 60%
 High                          Above 60% 

Exactly 40% and 60% count as Moderate.

Note: These cut-offs are simple thresholds chosen for this project. 
They are not universal biological standards.

## Results on Real Biological Data

The analyser was tested on real FASTA sequences from NCBI.


| Input             | Accession     | Length (bp) | GC      | Class   

| SARS-CoV-2        | [NC_045512.2] | 29,903      | 37.97%  | Low     
| Human
 mitochondrion      | [CP139510.1]  | 16,570      | 44.41%  | Moderate 
| Phage lambda      | [NC_001416.1] | 48,502      | 49.86%  | Moderate 
| *E. coli* K-12    | [NC_000913.3] | 4,641,652   | 50.79%  | Moderate 
| *M. tuberculosis*
   H37Rv            |[NC_000962.3]  | 4,411,532   | 65.61%  | High 

The two bacterial genomes (about 4.4–4.6 Mb) each processed in 
under one second on the test laptop described below, using Python 3.14.2. 
Runtime varies with the computer and its environment.

## Tested Environment

| Item             | Details 

| Laptop           | HP EliteBook x360 830 G8 Notebook PC 
| Processor        | 11th Gen Intel Core i5-1135G7 @ 2.40 GHz 
| Memory           | 16 GB RAM (15.69 GB usable) 
| Operating system | Windows 11, 64-bit 
| Terminal         | PowerShell in Visual Studio Code 
| Python           | 3.14.2 

## Limitations

- **Single-record FASTA files only:** a file with multiple records stops with an error.
- **Restricted DNA alphabet:** only A, C, G and T are accepted. 
Sequences with other characters, including ambiguity codes such as N, are rejected.
- **Real-data validation:** a second human mitochondrial 
FASTA file was rejected because it contained characters outside A, C, G and T.
- **Memory usage:** the whole FASTA file is read into memory before analysis.
 Testing covered sequences up to about 4.6 Mb.
- **GC classification:** the 40% and 60% thresholds are project-specific cut-offs.

## Running the Tests

Open a terminal in the project folder and run:

```bash
python test_sequence_analyser.py
```

Expected output:

```text
All tests passed.
```

## Project Structure


```text
single_sequence_analyser/
├── data/
│   ├── sample.fasta
│   ├── mito_CP139510.fasta
│   ├── phage_lambda.fasta
│   └── sarscov2_wuhan.fasta
├── tests/
│   └── fixtures/
├── sequence_analyser.py
├── test_sequence_analyser.py
├── LICENSE
├── .gitignore
└── README.md
```


The `data/large/` directory is not included in a fresh copy of the repository. 
Create it yourself if you download the larger reference genomes.


## Troubleshooting

### Invalid DNA characters detected

If the error mentions characters such as N, D or S:

- Make sure the FASTA header starts with `>`.
- Keep the whole header and description on one line.
- Make sure sequence lines contain only A, C, G and T.
- Remove any extra text or unsupported characters from the sequence.

Valid example:

```text
>Human_Mitochondrial_DNA
ATGCGTACGTAGCTAG
```

### Multiple FASTA records detected

An error like `Multiple FASTA records detected on line N` means your file
contains more than one record. Only one record per file is supported.

### File not found

An error like `[Errno 2] No such file or directory` means you should check that:

- The filename is correct.
- The FASTA file exists in the specified directory.
- You are running the command from the project folder.

```bash
python sequence_analyser.py data/sample.fasta
```

## Data Sources

Reference sequences come from the [NCBI](https://www.ncbi.nlm.nih.gov/) nucleotide database.

Included sample data:

- `sample.fasta`: synthetic DNA sequence created for testing.
- `mito_CP139510.fasta`: human mitochondrial DNA (CP139510.1).
- `phage_lambda.fasta`: phage lambda genome (NC_001416.1).
- `sarscov2_wuhan.fasta`: SARS-CoV-2 reference genome (NC_045512.2).

Large genomes tested separately and not included:

- *E. coli* K-12 (NC_000913.3).
- *Mycobacterium tuberculosis* H37Rv (NC_000962.3).

Download these from NCBI and place them in your own `data/large/` directory to reproduce the tests.

## License

This project is licensed under the MIT License. See the `LICENSE` file for details.