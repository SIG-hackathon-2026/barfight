# barfight

```mermaid
flowchart TD
    pod5([pod5]) --> raw
    raw(["Basecalled FASTQ"]) --> dorado["Dorado "]
    raw --> barbell["barbell"]
    dorado --> doracall(["Dorado calls"])
    barbell --> barbellcall(["barbell calls"])
    barbell --> barbellfq(["barbell FASTQ"])
    dorado --> doradofq(["Dorado FASTQ"])
    doracall --> agreement([agreement])
    barbellcall --> agreement
    doracall --> conflict(["Conflicting or mixed barcoes"])
    barbellcall --> conflict
    doradofq --> seqtk[seqtk subseq]
    seqtk --> dbfq(["Debarcoted FASTQ"])
    agreement --> seqtk
    dbfq --> idxpass[(Deacon index for debarcoded reads)]
    raw --> badfq(["FASTQ with bad barcode"])
    conflict --> badfq
    badfq --> Deacon
    idxpass --> Deacon
    #badfq --> idxfail[("Deacon index for conflicting reads")]
```

## Barcode hopping and contamination

Relevant tools:

- [barbell](https://github.com/rickbeeloo/barbell)
- [sassy](https://github.com/RagnarGrootKoerkamp/sassy)


Papers:

- [Sassy paper](https://academic.oup.com/bioinformatics/article/42/5/btag244/8691840)
- [Deacon paper](https://www.biorxiv.org/content/10.1101/2025.06.09.658732v1.full)
- [Barcode Crosstalk in ONT Multiplex Sequencing: Quantification and Mitigation Strategies](https://www.biorxiv.org/content/10.64898/2026.03.27.714689v1.full)

## Pixi and jupyter notebook

You can use [pixi](https://pixi.prefix.dev/latest/installation/) to setup an environment to check the jupyter notebook.

```bash
pixi run jupyter lab
```

Then open the jupyet notebook in your browser and go to `adapter_identification`

