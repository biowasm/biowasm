# Align two sequences locally (Smith-Waterman), then end to end (Needleman-Wunsch)
smith_waterman ACGT ACCCCGT
needleman_wunsch ACGT ACCCCGT

# List the substrings that repeat within a sequence, longest first
lcs ACGTACGATCGACTACGAC
