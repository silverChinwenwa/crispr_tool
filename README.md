# CRISPR-Cas9 Guide RNA Design Pipeline 

## A computational pipeline for SpCas9 guide RNA discovery, on-target activity prediction, off-target screening, and candidate ranking across Human Chromosome 1 (GRCh38).

This is a computational pipeline for identifying, evaluating, and prioritizing candidate single-guide RNAs (sgRNAs) for CRISPR-Cas9 genome editing.
The pipeline uses the human reference genome chromosome 1 (GRCh38) to identify potential SpCas9 target sites, extract candidate guide sequences, predict their 
on-target activity using the original Azimuth model, evaluate potential off-target sites using Cas-OFFinder, and rank candidates based on their predicted activity 
and genomic specificity.

The project was developed using Python, with the original Azimuth prediction model integrated through a *Python 2.7* compatibility environment and Cas-OFFinder 3.0.0 
used for off-target sequence alignment. The initial guide discovery and *on-target scoring* stage generated approximately 25 million candidate records. To make the 
computationally intensive off-target analysis manageable, candidates were then prioritized by their Azimuth scores, and the **top 5,000** candidates were selected 
for off-target scoring. The final output is a ranked collection of candidate guide RNAs selected using their predicted on-target activity and off-target scores.

## Biological Background

- *CRISPR-Cas9 and Guide RNA Design*
CRISPR-Cas9 is a genome-editing system that uses a guide RNA to direct the Cas9 nuclease to a complementary DNA sequence. For the commonly used **Streptococcus pyogenes
Cas9 (SpCas9)**, the guide RNA contains a 20-nucleotide targeting sequence, commonly called the spacer or protospacer sequence. SpCas9 generally recognizes a
** adjacent motif (PAM)** in this order for the forward strand: *5′-NGG-3*. Here, N represents any nucleotide (A, T, C, or G), while GG represents two consecutive guanine nucleotides.
The PAM is required for conventional SpCas9 target recognition and cleavage. A sequence that resembles the guide RNA target but lacks a compatible PAM is not considered
a conventional canonical SpCas9 cleavage site.


- *On-Target Activity*
On-target activity describes how effectively a guide RNA is predicted to direct Cas9-mediated cleavage at its intended target site. This is because different guide
sequences can have different predicted activities, even when they target the same general genomic region. This project uses the original Azimuth V3 model, associated
with the **Doench et al. 2016** guide RNA activity prediction framework, to estimate on-target activity.
*Azimuth produces a numerical prediction score. This score is a model output, not an experimental measurement or a probability of successful editing.*


- *Off-Target Activity*
Off-target activity occurs when a guide RNA recognizes and potentially directs Cas9 to an unintended genomic location with sufficient sequence similarity and a compatible PAM.
A guide RNA may have multiple potential off-target sites because similar DNA sequences can occur at different genomic positions. The off-target screening here evaluates sequence
similarity between each candidate guide and other locations in the reference genome using **Cas-OFFinder** to identify genomic matches with up to three mismatches, subject to
the specified PAM pattern.


## Reference Genome and Dataset


| **Property** | **Description** |
| --- | --- | --- |
| Organism | *Homo sapiens* | 
| Reference assembly | GRCh38 |
| Chromosome | Chromosome 1 |
| GenBank accession | CM000663.2 |
| Reference source | NCBI |
| Input format | FASTA |
| Approximate sequence length | 248.96 million nucleotides |


## Pipeline Workflow

- Reference genome loading and sequence preparation.
- PAM identification and candidate guide extraction.
- Guide sequence filtering.
- Azimuth on-target activity prediction.
- Candidate prioritization and selection.
- Cas-OFFinder off-target screening.
- Off-target result processing and aggregation.
- Final guide RNA ranking.



<img width="1344" height="756" alt="Crispr Pipeline Workflow" src="https://github.com/user-attachments/assets/3ea3a473-7d91-473e-b15a-25bc5ac7954e" />

## On-Target Activity Prediction Using Azimuth

The original Azimuth V3 model was integrated into the pipeline to predict the on-target activity of candidate SpCas9 guide sequences.

The model files used include:
- V3_model_nopos.pickle
- V3_model_full.pickle
The scoring implementation uses the original Azimuth package and its associated prediction framework.


## On-Target Scoring Results

The completed scoring process recorded: **24,957,753** guide records.

The final processing session reported:
- Total recorded guide records:  24,957,753
- Invalid or out-of-bounds candidates reported in final session: 308

The output file was: *azimuth_on-target_scores_resumable.csv*
The CSV contains:

- index:  Genomic index associated with the candidate
- strand: Forward or reverse orientation
- sequence: 30-nucleotide Azimuth context
- score: Predicted Azimuth on-target activity score


## Python Compatibility

Because the original Azimuth implementation depends on older Python libraries, a separate Python 2.7 virtual environment was configured.
The main project runs using a modern Python environment, while the Azimuth scoring component runs through a separate compatibility environment.
The integration uses two scripts:

- azimuth_bridge.py: receives candidate sequences from the main Python environment and communicates with the legacy scorer.
- azimuth_scorer.py: executes the original Azimuth prediction functionality.
- JSON is used to transfer sequence information and prediction results between the two environments.
*This approach allows the main pipeline to use modern Python while preserving compatibility with the original Azimuth implementation.*


## Batch Processing and Resumability
Given the large number of candidate sequences, scoring was performed in batches rather than submitting the entire dataset at once.


## Off-Target Analysis Using Cas-OFFinder
- Off-target screening was performed using: **Cas-OFFinder 3.0.0**
*Cas-OFFinder is a computational tool designed to identify potential CRISPR off-target sites by searching a reference genome for sequences similar to a supplied guide RNA sequence.
The project used the GPU-accelerated implementation through OpenCL.*

The 20-nucleotide protospacer was extracted from each selected 30-nucleotide sequence context.
- Given the 30-nucleotide structure: 4 nt upstream + 20 nt protospacer + 3 nt PAM + 3 nt downstream
The 20-nucleotide occupies positions 5–24 when counted from 1, corresponding to Python slice [4:24].
Duplicate protospacer sequences were removed before generating the Cas-OFFinder input.
This prevents identical guide sequences from being submitted repeatedly for the same sequence search.

The Cas-OFFinder input was configured to:
- Search the GRCh38 chromosome 1 reference.
- Consider both DNA strands.
- Use a canonical NGG PAM requirement.
- Allow up to three mismatches.
- The search pattern used was: NNNNNNNNNNNNNNNNNNNNNGG
*The pattern represents a 20-nucleotide protospacer followed by the canonical NGG PAM.*



## Interpreting the Results
The resulting alignment output was processed using Python and pandas.
The output contains genomic matching information, including the guide sequence, mismatch information, genomic location, and strand.
The results were parsed and aggregated by guide sequence.
Only matches satisfying the configured Cas-OFFinder search conditions were considered in the off-target analysis.

The ranking strategy prioritizes candidates with:
- Higher Azimuth on-target scores.
- Fewer predicted off-target sites.
- 
Candidates satisfying the specificity threshold were sorted in descending order of Azimuth score.
This produces a ranked list of guide RNA candidates that balance predicted on-target activity with the number of identified potential off-target sites.

The final output is: **Final-Ranked-Guide-RNAs.csv**


## Technologies and Tools

*Python 3.14
Python 2.7
NumPy
pandas
SciPy
Biopython
Azimuth V3
Cas-OFFinder 3.0.0
OpenCL
FASTA
CSV*


## References
- Doench, J. G., et al. (2016). Optimized sgRNA design to maximize activity and minimize off-target effects of CRISPR-Cas9. Nature Biotechnology, 34, 184–191.
https://doi.org/10.1038/nbt.3437
- Microsoft Research. Azimuth: Predicting the activity of guide RNAs for CRISPR-Cas9 genome editing.
https://github.com/MicrosoftResearch/Azimuth
- Cas-OFFinder. Source code and software documentation.
https://github.com/snugel/cas-offinder
- National Center for Biotechnology Information (NCBI). Reference genome resources.
https://www.ncbi.nlm.nih.gov/





