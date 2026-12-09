# Exterior-rank sampling, cross-intersecting hereditary families, and the Holroyd–Talbot conjecture

Qian Peng and Peiwei Wu. December 10, 2026. Version 1.0.0.

[Read the preprint](exterior_rank_hereditary_ekr_and_trees.pdf) · [TeX source](manuscript/exterior_rank_hereditary_ekr_and_trees.tex)

The companion paper develops the singleton-label trace inequality used for independent graph witnesses. Q. Peng and P. Wu, *Uniform trace inequalities and the Holroyd–Talbot conjecture for split, simplicial, and pendant graphs*, December 10, 2026. [Companion preprint, DOI 10.5281/zenodo.25019793](https://doi.org/10.5281/zenodo.25019793)

## Results

For a uniform $s$-face of any hereditary family with minimum facet size at least $m$, the wedge of general-position columns in dimension $m$ belongs to a subspace with probability at most its relative dimension. The inequality is strict for a nonzero proper subspace when $0<s<m$ and every facet is larger than $m$. Uniform faces at complementary ranks in two different hereditary hosts can be coupled to be disjoint.

A single distribution on a two-point cover bounds an intersecting family's size by weighted star degrees across all hosts at $\mu\ge 2r$. It also controls all mixed ranks $k\le R$ at $\mu\ge R+k$. Independent exception wedges give another all-rank allocation, including every family of diversity at most $r$. For triples, every hereditary host satisfies the star bound at minimum facet size six, and every maximizer is a full star from seven. For $R\le3$ one allocation works across all mixed ranks and all eligible hosts. The paper gives explicit weights with denominator at most thirty and a sharp fractional star-rank obstruction of $21/2$ against a budget of ten.

A martingale allocation survives identification of disjoint bags of labels. Counting the lost copies of equal tails gives mixed traces on a clique with isolates. For trees whose internal vertices without a leaf neighbor induce at most one edge, this proves the weak and strict Holroyd–Talbot bounds at every eligible rank. The paper also treats boundary facets of vertex multiplicity at most two, including an uncentered extremizer on the triangle of overlap blocks in odd ranks.

The small-intersecting-core proposition uses a weighted Boolean inequality. The other main results have self-contained proofs. [Chang, Liu and Liu, Proposition 5.3](https://arxiv.org/html/2609.19123v1#S5)

## Reproducing the checks

Run the standard-library verifier from a checkout or an unpacked release with Python 3.8 or later.

~~~sh
OMP_NUM_THREADS=1 PYTHONHASHSEED=17 python3 -W error scripts/verify_exterior_rank_hereditary_ekr.py
OMP_NUM_THREADS=1 PYTHONHASHSEED=913 python3 -W error scripts/verify_exterior_rank_hereditary_ekr.py
shasum -a 256 -c SHA256SUMS.txt
~~~

The two runs produce identical JSON. The program enumerates all 1,450 hereditary hosts on five labels with minimum facet size at least three, including every possible incidence pattern of a wedge subspace in degrees one and two for its specified representation. It checks 31,087 maximal intersecting triple families on full grounds of six through eight labels, and another 31,917 on six specified graph hosts, using the same explicit allocation on every tested restriction of a given family. It verifies both sides of the fractional optimum, constructs integral coupling tables, evaluates bag minors modulo 1009, and checks the facet and forest obstructions. [Verifier](scripts/verify_exterior_rank_hereditary_ekr.py) · [Exact counts and certificates](verification/verification_summary.json)

For the following trees, start with an edge and attach the indicated numbers of two-edge paths at its two ends. At rank three the search enumerates all maximizing families in the intersection graph of the original independent sets. The higher-rank rows check the full levels, the compressed traces, and every slice degree used in the proof.

| Paths at endpoints | Vertices | Rank | Minimum facet | Result |
| --- | ---: | ---: | ---: | --- |
| 2 and 4 | 14 | 3 | 6 | Optimum 55, exactly 6 full stars |
| 2 and 5 | 16 | 3 | 7 | Optimum 78, exactly 7 full stars |
| 2 and 6 | 18 | 4 | 8 | 93 positive-rank slices, maximum star 379 |
| 3 and 7 | 22 | 5 | 10 | 386 positive-rank slices, maximum star 2,625 |

## Building the PDF

The release was typeset with Tectonic 0.17.0. The fixed epoch sets the PDF creation date to December 10, 2026 UTC.

~~~sh
SOURCE_DATE_EPOCH=1796860800 tectonic --keep-logs --outdir manuscript manuscript/exterior_rank_hereditary_ekr_and_trees.tex
cp manuscript/exterior_rank_hereditary_ekr_and_trees.pdf exterior_rank_hereditary_ekr_and_trees.pdf
~~~

## Rebuilding the source archive

Run the following from the release directory. It normalizes member order, modes, ownership, timestamps and the gzip header. The internal checksum manifest covers the payload. The external manifest also covers the archive.

~~~python
import gzip
import hashlib
import io
import tarfile
from pathlib import Path

stem = "exterior-rank-hereditary-ekr-and-trees-v1.0.0"
paper = "exterior_rank_hereditary_ekr_and_trees"
names = [".gitignore", ".zenodo.json", "CITATION.cff", "LICENSE", "README.md",
         paper + ".pdf", "manuscript/" + paper + ".tex",
         "scripts/verify_exterior_rank_hereditary_ekr.py",
         "verification/verification_summary.json"]
payload = {name: Path(name).read_bytes() for name in names}

def checksum(name, data):
    return hashlib.sha256(data).hexdigest() + "  " + name + "\n"

manifest = "".join(checksum(n, payload[n]) for n in sorted(payload))
payload["SHA256SUMS.txt"] = manifest.encode("ascii")
archive = Path(stem + ".tar.gz")
with archive.open("wb") as raw:
    with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=9) as gz:
        with tarfile.open(fileobj=gz, mode="w", format=tarfile.USTAR_FORMAT) as tar:
            for name, data in sorted(payload.items()):
                entry = tarfile.TarInfo(stem + "/" + name)
                entry.size = len(data)
                entry.mtime = 1796860800
                entry.mode = 0o755 if name.endswith(".py") else 0o644
                tar.addfile(entry, io.BytesIO(data))
Path("SHA256SUMS.txt").write_text(manifest + checksum(archive.name, archive.read_bytes()),
                                  encoding="ascii")
~~~

Citation metadata identify Qian Peng as corresponding author. The manuscript is licensed under CC BY 4.0 and the verifier under the MIT License. [Citation](CITATION.cff) · [License](LICENSE)
