# Cheminformatics analysis of benzodiazepines

## Benzodiazepines 
Benzodiazepines are a class of psychoactive compounds characterized by a chemical core composed of fused benzene and diazepine rings. Clinically used benzodiazepines exhibit anxiolytic, sedative, hypnotic, anticonvulsant and muscle-relaxant effects.

Their principal molecular targets are GABA<sub>A</sub>  receptors ligand-gated ion channels responsible for a major component of fast inhibitory neurotransmission in the central nervous system.

Classical therapeutic benzodiazepines act primarily as positive allosteric modulators of benzodiazepine-sensitive GABA<sub>A</sub> receptors. Rather than activating
the receptor in the absence of GABA, they bind to an allosteric recognition site and enhance the receptor response to GABA.

GABA binding promotes opening of the receptor-associated chloride channel. Benzodiazepine modulation therefore enhances GABA-ergic inhibitory signaling and reduces neuronal excitability.

![Chemical_structure](data/chemical_structure.png)

![Compounds](results/figures/molecule_grid.png) 

## Molecular descriptors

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

## Physicochemical space 

### LogP

The partition coefficient can be written as:

$$
P =
\frac{[X]_{\mathrm{octanol}}}
     {[X]_{\mathrm{water}}}
$$

and LogP is defined as:

$$
\mathrm{LogP} =
\log_{10}(P)
=
\log_{10}
\left(
\frac{[X]_{\mathrm{octanol}}}
     {[X]_{\mathrm{water}}}
\right)
$$

Higher LogP values therefore indicate a stronger preference of the neutral
molecule for a non-polar environment.

Within the analysed dataset, midazolam has the highest calculated value:

$$
\mathrm{LogP}_{\mathrm{midazolam}} = 4.32
$$

whereas chlordiazepoxide has the lowest:

$$
\mathrm{LogP}_{\mathrm{chlordiazepoxide}} = 1.85
$$

Thus, according to the calculated descriptor:

$$
\mathrm{LogP}_{\mathrm{midazolam}}
>
\mathrm{LogP}_{\mathrm{chlordiazepoxide}}
$$

LogP values were estimated using the RDKit Crippen model.

### TPSA

TPSA (Topological Polar Surface Area) describes the topological contribution of polar atoms, primarily nitrogen and oxygen, to the molecular surface.

Nitrazepam and clonazepam have the highest TPSA values in the analysed set:

$$
\mathrm{TPSA}_{\mathrm{nitrazepam}}
=
\mathrm{TPSA}_{\mathrm{clonazepam}}
=
84.60\ \mathrm{\AA^2}
$$

Midazolam has the lowest calculated TPSA:

$$
\mathrm{TPSA}_{\mathrm{midazolam}}
=
30.18\ \mathrm{\AA^2}
$$

The LogP–TPSA plot therefore compares two different molecular properties:

$$
\text{lipophilicity}
\quad \text{vs.} \quad
\text{polarity}
$$

![LogP vs TPSA for benzodiazepines](results/figures/logp_vs_tpsa.png)

An interesting example is the oxazepam–lorazepam pair:

$$
\mathrm{TPSA}_{\mathrm{oxazepam}}
=
\mathrm{TPSA}_{\mathrm{lorazepam}}
=
61.69\ \mathrm{\AA^2}
$$

while their LogP values differ:

$$
\mathrm{LogP}_{\mathrm{oxazepam}} = 2.45
$$

$$
\mathrm{LogP}_{\mathrm{lorazepam}} = 3.10
$$

Therefore:

$$
\mathrm{LogP}_{\mathrm{lorazepam}}
>
\mathrm{LogP}_{\mathrm{oxazepam}}
$$

despite essentially identical calculated TPSA values.

A similar relationship is observed for nitrazepam and clonazepam:

$$
\mathrm{TPSA}_{\mathrm{nitrazepam}}
=
\mathrm{TPSA}_{\mathrm{clonazepam}}
$$

but

$$
\mathrm{LogP}_{\mathrm{clonazepam}}
>
\mathrm{LogP}_{\mathrm{nitrazepam}}
$$

--- 

### Morgan fingerprints

Molecular structures were represented using Morgan fingerprints with a radius
of 2 and a fingerprint size of 2048 bits.

Morgan fingerprints encode local atomic environments into a binary
representation that can be compared quantitatively between molecules.

In this analysis:

- radius = 2
- fingerprint size = 2048 bits


## Tanimoto Similarity 
Pairwise structural similarity between Morgan fingerprints was calculated
using the Tanimoto coefficient:

$$
T(A,B)=\frac{c}{a+b-c}
$$

where:

- \(a\) is the number of active fingerprint bits in molecule A,
- \(b\) is the number of active fingerprint bits in molecule B,
- \(c\) is the number of active bits shared by both molecules.

The coefficient ranges from 0 to 1.

- `T = 1` — identical fingerprint representations,
- values closer to `0` — fewer shared structural features.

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

The strongest similarity is observed between lorazepam and oxazepam, followed by clonazepam and nitrazepam.
