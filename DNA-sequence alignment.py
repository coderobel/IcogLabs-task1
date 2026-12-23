from itertools import combinations


DNA = {
'Teff_Kuncho' : 'GAAATGTACAAGAAGGAGTATGCATCAATGTTGTCGTGTGGAACAAAAGCCAATGGATACGACTTACCAGCCTTGATCGTTACAATGGGTTAACAATTCGCTCAAGAGTCATGAAAGTCACTGTTATGGAGACCTTAGATTCGGATGTGA',
'Teff_Magna' : 'GTAATGTACAAGAAGGAGTATGCATCAACGATGTCGTGTGGAACAAAAGCCAATGGATACGACTTACCAGCCTTGATCGTTACAATGGGTTAACAATTCGCTCAAGAGTCATGAAAGTCACTGTTATGGAGACCTTAGATTCGGATGTGA',
'Finger_Millet/Dagussa' : 'AAAATGTACAAGTAGGAGTATGCATCAACGTCGTGTGGGACGAAGGCCAATGGATACGACTTACCAGCTTTGATCGTTACAATGGTTTAGCAATTCGCACGAGAGTCATGAAAGTCACCGTTATGGAGATCTTAGATCCGAATGTGA',
'Sorghum' : 'CAAATGTATAAGAAGGAGTATGCATCAATGTTGTTGTGTGGTACAAAAACCAATGGATATGACTTACCAGCCTTGATCGTTACAATGGGCCAGTGATTCGCTTAAGCTAGAGAGTCATAGAAGTCACGATTATGAACACTTCGGATTCGGATGTGA',
'Barley' : 'GAAACGTACAAGAAGGAGTATGGATCAGTATTGTCTCGTGGAATAAATACCAATGGATACGACTTACCAGCCTTGATCGTTACAAAGGGTCGACAATTCGCTCAAGAGTCGTGAAGGTCATGTAGACCTTAGACTCGGACGAGA',
'Enset' : 'GATGTGTACTAGGAGGAGTATATGCATCGATGTTGTCGAGTGGAACAAAGGCCAATGGATACCACTTACCGGCCTTGGGCGGTGACACGGGTTGACAAGTCACCCAAGAATCATATAACTCGCCTCTACGGTCTCAGGTCCGGATTTCA',
'Coffee' : 'TAAATGTATGGGTGGGAATACGCCTCGTTCCCTGAAGCTATATAGAATTATGGTCATTGCATTTGACTTAGCACCCGTGGTGGTTATAACAGCGTAACGGTTCGCTGACAGTCATTGAAACAGTCCTAACGGCAACCCTGGATCCAGGTATAG',
'Teff_new_species': 'TTCGGATCGCCAATGGATACGACTTACCAGCCTTGATCGTTACAATGGGTTAACAATTCGTAGCTA'
}

def align(a, b, match=1, mismatch=-1, gap=-2, free_ends=False):
    m, n = len(a), len(b)
    S = [[0] * (n + 1) for _ in range(m + 1)]
    if not free_ends:
        for i in range(m + 1): S[i][0] = i * gap
        for j in range(n + 1): S[0][j] = j * gap

    def sub(i, j):
        return match if a[i-1] == b[j-1] else mismatch

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            S[i][j] = max(S[i-1][j-1] + sub(i, j),
                          S[i-1][j] + gap,
                          S[i][j-1] + gap)

    # where the traceback starts
    i, j = m, n
    if free_ends:
        ends = [(m, k) for k in range(n + 1)] + [(k, n) for k in range(m + 1)]
        i, j = max(ends, key=lambda c: S[c[0]][c[1]])
    score = S[i][j]
    x = a[i:] + "-" * (n - j)
    y = "-" * (m - i) + b[j:]

    while i > 0 and j > 0:
        if S[i][j] == S[i-1][j-1] + sub(i, j):
            x, y = a[i-1] + x, b[j-1] + y
            i, j = i - 1, j - 1
        elif S[i][j] == S[i-1][j] + gap:
            x, y = a[i-1] + x, "-" + y
            i -= 1
        else:
            x, y = "-" + x, b[j-1] + y
            j -= 1

    x = a[:i] + "-" * j + x
    y = "-" * i + b[:j] + y
    return x, y, score          # last line of the function


for first, second in combinations(DNA, 2):
    fragment = 'Teff_new_species' in (first, second)
    x, y, score = align(DNA[first], DNA[second], free_ends=fragment)

    columns = list(zip(x, y))
    if fragment:   # ignore the free overhangs
        used = [k for k, (p, q) in enumerate(columns) if p != '-' and q != '-']
        columns = columns[used[0]:used[-1] + 1]

    identity = 100 * sum(p == q for p, q in columns) / len(columns)
    print(f"{first} vs {second}: score={score}, "
          f"identity={identity:.1f}%, columns={len(columns)}")

    for k in range(0, len(x), 60):
        print(x[k:k+60])
        print(y[k:k+60])
        print()

# ---------- Multiple sequence alignment (center-star) ----------
# 1. Pick the sequence most similar to the others (the center).
# 2. Align every other sequence to it with DP.
# 3. Merge the results, never removing a gap already added.

def merge(rows, c, s):
    """rows[0] is the gapped center; (c, s) is center vs the new sequence."""
    old = rows[0]
    out = [""] * (len(rows) + 1)
    i = j = 0
    while i < len(old) or j < len(c):
        old_gap = i < len(old) and old[i] == "-"
        new_gap = j < len(c) and c[j] == "-"
        take_old = old_gap or not new_gap
        take_new = new_gap or not old_gap
        for r, row in enumerate(rows):
            out[r] += row[i] if take_old else "-"
        out[-1] += s[j] if take_new else "-"
        i += take_old
        j += take_new
    return out


fragment_name = 'Teff_new_species'
full = [name for name in DNA if name != fragment_name]

totals = {name: sum(align(DNA[name], DNA[other])[2]
                    for other in full if other != name)
          for name in full}
center = max(totals, key=totals.get)

order = [center]
rows = [DNA[center]]
for name in [n for n in full if n != center] + [fragment_name]:
    c, s, _ = align(DNA[center], DNA[name], free_ends=(name == fragment_name))
    rows = merge(rows, c, s)
    order.append(name)

# check that no letters were lost or changed
for name, row in zip(order, rows):
    assert row.replace("-", "") == DNA[name]

print("Center sequence:", center)
print("Multiple alignment (* = same base in every sequence)\n")
stars = "".join("*" if len(set(col)) == 1 else " " for col in zip(*rows))
width = max(len(name) for name in order)
for k in range(0, len(rows[0]), 60):
    for name, row in zip(order, rows):
        print(f"{name:<{width}}  {row[k:k+60]}")
    print(f"{'':<{width}}  {stars[k:k+60]}\n")