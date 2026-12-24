DNA Sequence Alignment with Dynamic Programming

Alignment of nine crop DNA sequences in Python, with the alignment algorithms implemented from scratch (no alignment libraries).

The problem

Sequence alignment lines up DNA sequences, inserting gaps (-) where needed, to show where they match and where they differ. A mismatch suggests a substitution; a gap suggests an insertion or deletion.

Data

Nine sequences: Teff (Kuncho and Magna), Finger Millet/Dagussa, Sorghum, Barley, Enset, Coffee and a new teff sample. Eight are about 144-156 bases long. Teff_new_species is a 66-base fragment.

How it works
Dynamic programming

S[i][j] is the best score for aligning the first i bases of sequence a with the first j bases of sequence b:

S[i][j] = max(S[i-1][j-1] + match or mismatch,   # pair two bases
              S[i-1][j]   + gap,                 # gap in b
              S[i][j-1]   + gap)                 # gap in a

The table is filled bottom-up (tabulation). A traceback then rebuilds the aligned sequences.

Global and semi-global
	Global	Semi-global
First row and column	Gap penalties	Zeros
Traceback starts	Bottom-right cell	Best cell in last row or column
Used for	Full-length pairs (28)	Pairs with the fragment (8)
Percent identity

Matching columns divided by compared columns. For fragment pairs, the overhanging ends are excluded.

Center-star multiple alignment
Choose the full-length sequence with the highest total pairwise score (Teff_Kuncho).
Align each other sequence to it.
Merge the alignments, keeping gaps already added.
Check that removing gaps restores every original sequence.
Example
align("GAT", "GT")  ->  ("GAT", "G-T", 0)
Features
Global alignment (Needleman-Wunsch) for the full-length sequences
Semi-global alignment (free end gaps) for pairs involving the short Teff_new_species fragment
All 36 pairwise comparisons, with score, percent identity and aligned sequences
Multiple sequence alignment of all nine sequences using the center-star method
Scoring
Match	Mismatch	Gap
+1	-1	-2
How to run

Requires Python 3. No third-party packages are needed.

bash
python "DNA-sequence alignment.py"
Selected results

Comparison with Teff_Kuncho:

Sequence	Identity
Teff_Magna	98.0%
Finger Millet/Dagussa	88.0%
Teff_new_species (66-column overlap)	84.8%
Barley	84.7%
Sorghum	83.3%
Enset	74.5%
Coffee	59.6%



Limitations - 
Time and memory are O(mn) for each pair.
Center-star is a heuristic and does not guarantee the best multiple alignment.
Scoring values were chosen for simplicity, not fitted to biological data.
Sequence similarity alone does not establish evolutionary relationships.
Possible improvements
Local alignment (Smith-Waterman) to find shared regions.
Affine gap penalties (Gotoh).
A heatmap of pairwise identities.
Testing how different scoring values change the results.
