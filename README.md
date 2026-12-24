DNA Sequence Alignment with Dynamic Programming

Alignment of nine crop DNA sequences in Python, with the alignment algorithms implemented from scratch (no alignment libraries).

Features
Global alignment (Needleman-Wunsch) for the full-length sequences
Semi-global alignment (free end gaps) for pairs involving the short Teff_new_species fragment
All 36 pairwise comparisons, with score, percent identity and aligned sequences

Scoring
Match	Mismatch	Gap
+1	-1	-2
How to run

Requires Python 3. No third-party packages are needed.

bash
python "DNA-sequence alignment.py"
Selected results

Comparison with Teff_Kuncho:

Sequence	   Identity
Teff_Magna - 98.0%
Finger Millet/Dagussa	 - 88.0%
Teff_new_species (66-column overlap) -84.8%
Barley -	84.7%
Sorghum - 83.3%
Enset	- 74.5%
Coffee - 59.6%

Limitations
Time and memory are O(mn) for each pair.

Scoring values were chosen for simplicity, not fitted to biological data.
Sequence similarity alone does not establish evolutionary relationships.
