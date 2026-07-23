# methylfix classification logic (summary)

## 1. Background

EM-seq converts unmethylated **C** to **T** in reads. At a CpG:

- Methylated → read shows **CG**
- Unmethylated → read shows **TG**

A heterozygous SNP at or near a CpG can make methylation tools misread the signal. **Confounding** means methylation at that CpG cannot be measured reliably.

methylfix classifies each het SNP and each impacted CpG, then masks confounding positions in the output FASTA.

---

## 2. Why genotypes are confounding

| Problem | Example | Why it confounds |
|--------|---------|------------------|
| **C>T in a CpG** | `CG` → `TG` on one allele | Indistinguishable from unmethylated CpG in reads |
| **G>other in a CpG** | `CG` → `CA/C/T` on one allele | Non-CG methylation (rare) can be misread as CpG methylation |
| **Opposite-haplotype dyads** | `TG`, `CC`, `CT`, `CA` | The allele on the other haplotype mimics EM-seq conversion or breaks CpG geometry |
| **No phase between adjacent hets** | SNP–SNP dyad could be `CG` | Cannot know if C and G are on the same haplotype → **ambiguous** |

**Confounding dyads** (used in phased/consecutive logic): `TG`, `CC`, `CT`, `CA`.

---

## 3. Classification outcomes

| Class | Meaning | Modified FASTA |
|-------|---------|----------------|
| **confounding** | mCG not measurable | SNP base → `N` |
| **ambiguous** | CpG may or may not exist; phase unknown | SNP base → `N` |
| **non-confounding** | mCG measurable | De novo: substitute ALT; existing CpG: leave REF |
| **ignore** | No CpG involvement | No change |

SNPs and CpGs are classified **separately**. A SNP can be confounding while an adjacent CpG is non-confounding (offset case).

---

## 4. Standalone heterozygous SNPs

Applies to isolated het SNPs (no adjacent het neighbour). Uses local flanks: `[5′][REF/ALT][3′]`.

### SNP overlaps an existing CpG (`in_cpg = True`)

| SNP | Outcome |
|-----|---------|
| G>A/C/T | **confounding** (G-allele problem) |
| C>T | **confounding** |
| C>A or C>G (not offset) | **non-confounding** |

### SNP does not overlap a CpG — may form a **de novo** CpG

| Pattern | Example | Outcome |
|---------|---------|---------|
| ALT not C/G, or no C/G neighbour | — | **ignore** |
| `CpG` from `5′C` + `ALTG` | CpH: H>G, 5′=C | **confounding** |
| `TpG`: T>C, 3′=G | TpG | **confounding** |
| `ApG`: A>C, 3′=G | ApG | **non-confounding** |
| `GpG`: G>C, 3′=G, 5′≠C | GpG | **non-confounding** |

### CpG annotations (standalone)

CpGs get their **own** classification (independent of the SNP class, except offset SNPs are always confounding):

**Existing CpG** (same rules as in-CpG SNP above, without offset override on the CpG row).

**De novo CpG**:

| Forms from | Outcome |
|------------|---------|
| `5′C` + `ALTG` | **confounding** |
| `ALTC` + `3′G` where REF=T | **confounding** (TpG) |
| `ALTC` + `3′G` otherwise | **non-confounding** |

---

## 5. Offset CpGs

An **offset CpG** forms when a het SNP **inside** an existing CpG creates a **new** CpG on one haplotype, staggered from the original:

```
Ref:     C G          (one CpG)
Sample:  C G  vs  C C  (C>G with 5′C → new CpG offset from original)
         hap1    hap2
```

**Detection:** `C>G` with 5′=`C` inside a CpG, or `G>C` with 3′=`G` inside a CpG.

**Handling:**

| Entity | Classification |
|--------|----------------|
| **SNP** | Always **confounding** → masked to `N` |
| **Existing CpG** | Classified normally (often **non-confounding** for `C>G` with 5′C) |
| **De novo CpG** | Classified on its own dyad (often **confounding** for the offset pair) |

The SNP is always masked because the staggered dyads make the locus unreliable at the SNP position, even when one of the two CpGs is quantifiable.

---

## 6. Consecutive heterozygous SNPs

**Consecutive** = two or more adjacent het SNPs (partitioned separately from standalone hets). Each run gets a `group` id. Classification depends on **phase**.

### Unphased consecutive

Phase between neighbours is unknown. For each SNP, methylfix checks dyads to the **left** and **right**:

- **Neighbour = global flank** (fixed base outside the group): classify the dyad with normal rules (`classify_dyad`).
- **Neighbour = another het SNP**: if `C` and `G` could pair → **ambiguous** (SNP and CpG).

**Offset within group:** overlapping CpG intervals from different dyads → affected SNPs → **confounding**.

### Phased consecutive

With phased GT (`0|1`, `1|0`), methylfix builds two haplotype strings and finds `CG` dinucleotides on each.

For each CpG on one haplotype, the **opposite haplotype's dyad** at that position is classified:

- Opposite dyad in `{TG, CC, CT, CA}` → **confounding**
- Otherwise → **non-confounding**

**Per-SNP class** = worst class among CpGs that touch that SNP, with special case:

- **Staggered/overlapping** CpGs across haplotypes → touching SNPs → **confounding**
- No CpG touches the SNP → **ignore**

---

## 7. Homozygous SNPs (brief)

Homozygous alts (`1/1`) are applied to the reference before het classification. They **destroy** or **create** CpGs in the intermediate genome (`impact`: destroy / create / both / none). Het classification runs on the hom-substituted reference.

---

## 8. Key principles

1. **SNP unit** — standalone hets are classified per SNP; consecutive hets as a group.
2. **CpG unit** — each CpG (existing or de novo) gets its own class for reporting and BED export.
3. **Offset** — SNP always confounding; CpGs classified independently.
4. **Phase matters** — unphased SNP–SNP dyads → ambiguous; phased → haplotype model.
5. **Worst wins** — when multiple CpGs touch one SNP, the most severe class applies.

---

## References

- Implementation: `src/methylfix/classification.py`, `src/methylfix/snps_consecutive.py`
- Tests: `tests/test_classification.py`, `tests/test_standalone_het.py`, `tests/test_consecutive_het.py`
- Detailed specs: `tmp-docs/classification-logic.md`, `consecutive-snps-plan.md`
