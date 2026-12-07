# vep_annotation

Scripts for the functional annotation of the simulated and derived variants with
[VEP](https://www.ensembl.org/info/docs/tools/vep/index.html) ([reference](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-016-0974-4)),
part of **step 5**. Rules: `workflow/rules/vep_annotation.smk`. Conservation scores (GERP, phastCons, phyloP) are computed
by other rules (`gerp_annotation/`, `phast_annotation/`, `combine_annotations/`) and joined to this table afterwards.

| Script | Rule | What it does |
|--------|------|--------------|
| `vep.sh` | `run_vep` (also `run_genome_vep` in step 8) | Runs Ensembl VEP (in the `vep` container) and pre-processes the output to reformat the variant position data |
| `VEP_process.py` | `process_vep` (also `process_genome_vep` in step 8) | Processes the VEP output into the table `results/annotation/vep/{type}/chr<N>_vep.tsv`: picks the most deleterious consequence for each variant, adds Grantham scores and codes the consequences with the abbreviations below |

**Abbreviations used for the consequences:**

|Abr.|Consequence|Abr.|Consequence|
|:--|:--|:--|:--|
|**SG**|Stop_Gained|**NS**|Non_Synonymous (missense)|
|**IF**|Inframe_Insertion|**FS**|Frame_Shift|
|**SL**|Stop_Lost|**CS**|Canonical_Splice (splice donor)|
|**S**|Splice_Site (splice donor)|**NC**|Noncoding_Change (non-coding exon)|
|**SN**|Synonymous|**IG**|Intergenic|
|**DN**|Downstream|**UP**|Upstream|
|**R**|Regulatory_Region|**U5**|5Prime_UTR|
|**U3**|3Prime_UTR|**I**|Intronic|
|**O**|Unknown||

The order of the abbreviations in `VEP_process.py` (`HIERARCHY1`) is the ranking from most to least deleterious.

## Dependencies

VEP itself runs in the container `ensemblorg/ensembl-vep:release_111.0`; the cache must match release 111
(`annotation.vep.cache.directory`, bound into the container). `process_vep` runs in `workflow/envs/common.yml`.

## To do

- Implement the SIFT annotation (not part of the workflow yet).
