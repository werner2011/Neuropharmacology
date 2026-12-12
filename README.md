# Cheminformatics analysis of benzodiazepines

## Benzodiazepines

Benzodiazepines are a class of psychoactive compounds characterized by a
chemical core composed of fused benzene and diazepine rings. Clinically used
benzodiazepines exhibit anxiolytic, sedative, hypnotic, anticonvulsant, and
muscle-relaxant effects.

Their principal molecular targets are GABA<sub>A</sub> receptors, ligand-gated
ion channels responsible for a major component of fast inhibitory
neurotransmission in the central nervous system.

Classical therapeutic benzodiazepines act primarily as positive allosteric
modulators of benzodiazepine-sensitive GABA<sub>A</sub> receptors. Rather than
activating the receptor in the absence of GABA, they bind to an allosteric
recognition site and enhance the receptor response to GABA.

GABA binding promotes opening of the receptor-associated chloride channel.
Benzodiazepine modulation therefore enhances GABAergic inhibitory signaling
and reduces neuronal excitability.

![Chemical structure](data/chemical_structure.png)

### Analysed compounds

![Analysed compounds](results/figures/molecule_grid.png)

---

## Molecular descriptors

Selected physicochemical molecular descriptors were calculated using RDKit.

| Compound | LogP | TPSA [Å²] | QED |
|---|---:|---:|---:|
| chlordiazepoxide | 1.85 | 48.19 | 0.873 |
| nitrazepam | 2.38 | 84.60 | 0.677 |
| oxazepam | 2.45 | 61.69 | 0.846 |
| temazepam | 2.47 | 52.90 | **0.879** |
| clonazepam | 3.04 | 84.60 | 0.682 |
| lorazepam | 3.10 | 61.69 | 0.848 |
| diazepam | 3.15 | 32.67 | 0.792 |
| alprazolam | 3.58 | 43.07 | 0.689 |
| flurazepam | 4.00 | 35.91 | 0.751 |
| midazolam | **4.32** | **30.18** | 0.655 |

LogP describes estimated lipophilicity, TPSA describes topological polar
surface area, and QED is a heuristic measure of drug-likeness.

The complete descriptor table is available in:

[benzodiazepines_2d_analysis.csv](results/benzodiazepines_2d_analysis.csv)

---

## Physicochemical space

### LogP

The partition coefficient describes the distribution of the neutral form of a
compound between a non-polar phase and water.

It can be written as:

```math
P =
\frac{[X]_{\mathrm{octanol}}}
     {[X]_{\mathrm{water}}}
```

LogP is defined as:

```math
\mathrm{LogP}
=
\log_{10}(P)
=
\log_{10}
\left(
\frac{[X]_{\mathrm{octanol}}}
{[X]_{\mathrm{water}}}
\right)
```

Higher LogP values indicate a stronger predicted preference of the neutral
molecule for a non-polar environment relative to water.

Within the analysed dataset, midazolam has the highest calculated LogP:

```math
\mathrm{LogP}_{\mathrm{midazolam}} = 4.32
```

whereas chlordiazepoxide has the lowest:

```math
\mathrm{LogP}_{\mathrm{chlordiazepoxide}} = 1.85
```

Therefore:

```math
\mathrm{LogP}_{\mathrm{midazolam}}
>
\mathrm{LogP}_{\mathrm{chlordiazepoxide}}
```

LogP values were estimated using the RDKit Crippen model.

---

### TPSA

TPSA (Topological Polar Surface Area) describes the topological contribution
of polar atoms, primarily nitrogen and oxygen, to the molecular surface.

Nitrazepam and clonazepam have the highest TPSA values in the analysed set:

```math
\mathrm{TPSA}_{\mathrm{nitrazepam}}
=
\mathrm{TPSA}_{\mathrm{clonazepam}}
=
84.60\ \mathrm{\AA^2}
```

Midazolam has the lowest calculated TPSA:

```math
\mathrm{TPSA}_{\mathrm{midazolam}}
=
30.18\ \mathrm{\AA^2}
```

The LogP–TPSA plot therefore compares two different physicochemical
properties:

```math
\text{lipophilicity}
\quad \text{vs.} \quad
\text{polarity}
```

![LogP vs TPSA for benzodiazepines](results/figures/logp_vs_tpsa.png)

An interesting example is the oxazepam–lorazepam pair. Both compounds have
the same calculated TPSA:

```math
\mathrm{TPSA}_{\mathrm{oxazepam}}
=
\mathrm{TPSA}_{\mathrm{lorazepam}}
=
61.69\ \mathrm{\AA^2}
```

while their LogP values differ:

```math
\mathrm{LogP}_{\mathrm{oxazepam}} = 2.45
```

```math
\mathrm{LogP}_{\mathrm{lorazepam}} = 3.10
```

Therefore:

```math
\mathrm{LogP}_{\mathrm{lorazepam}}
>
\mathrm{LogP}_{\mathrm{oxazepam}}
```

despite their identical calculated TPSA values.

A similar relationship is observed for nitrazepam and clonazepam:

```math
\mathrm{TPSA}_{\mathrm{nitrazepam}}
=
\mathrm{TPSA}_{\mathrm{clonazepam}}
```

but:

```math
\mathrm{LogP}_{\mathrm{clonazepam}}
>
\mathrm{LogP}_{\mathrm{nitrazepam}}
```

These examples illustrate that structurally related compounds can retain
similar polarity while differing in lipophilicity.

---

## Morgan fingerprints

Molecular structures were represented using Morgan fingerprints.

In this analysis:

- radius = 2
- fingerprint size = 2048 bits

Morgan fingerprints encode local atomic environments into a binary molecular
representation. This allows structural features of different molecules to be
compared quantitatively.

The analysis can therefore be represented as:

```math
\text{molecular structure}
\longrightarrow
\text{Morgan fingerprint}
\longrightarrow
\text{structural similarity}
```

---

## Tanimoto similarity

Pairwise structural similarity between Morgan fingerprints was calculated
using the Tanimoto coefficient:

```math
T(A,B)
=
\frac{c}{a+b-c}
```

where:

- $a$ is the number of active fingerprint bits in molecule A,
- $b$ is the number of active fingerprint bits in molecule B,
- $c$ is the number of active bits shared by both molecules.

The coefficient satisfies:

```math
0 \leq T(A,B) \leq 1
```

A fingerprint compared with itself gives:

```math
T(A,A)=1
```

The Tanimoto coefficient is also symmetric:

```math
T(A,B)=T(B,A)
```

Therefore, the diagonal of the similarity matrix is equal to 1 and the matrix
is symmetric.

The complete similarity matrix is available here:

[Tanimoto similarity matrix](results/tanimoto_similarity.csv)

![Tanimoto similarity heatmap](results/figures/tanimoto_similarity.png)

### Highest structural similarities

| Compound A | Compound B | Tanimoto |
|---|---|---:|
| lorazepam | oxazepam | **0.750** |
| clonazepam | nitrazepam | **0.729** |
| diazepam | temazepam | 0.592 |
| oxazepam | temazepam | 0.592 |
| diazepam | alprazolam | 0.580 |
| flurazepam | midazolam | 0.508 |

The strongest structural similarity is observed between lorazepam and
oxazepam:

```math
T(\mathrm{lorazepam},\mathrm{oxazepam}) = 0.750
```

followed by clonazepam and nitrazepam:

```math
T(\mathrm{clonazepam},\mathrm{nitrazepam}) = 0.729
```

A Tanimoto similarity of 0.750 should not be interpreted as the molecules
being "75% identical". The value describes similarity between their selected
Morgan fingerprint representations.
