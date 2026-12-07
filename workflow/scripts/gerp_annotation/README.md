# gerp_annotation

Scripts for the **GERP** conservation scores, part of **step 5**. Rules: `workflow/rules/gerp_annotation.smk`.

| Script | Rule | What it does |
|--------|------|--------------|
| `gerp_to_position.py` | `gerp2coords` | Maps the per-column GERP output of a chunk back to reference positions (writes `GERP_NS` and `GERP_RS` per position) |

`gerpcol` itself (rule `compute_gerp`) runs in the `gerp` container on the pruned alignment chunks
(`results/alignment/pruned/chr<N>/`) and the tree in `annotation.conservation.gerp.tree`. The chunk results are
combined with the phast scores by `combine_annotations/combine_constraint.py`.

`gerp_to_position.py` is adapted from the [GenErode pipeline](https://github.com/NBISweden/GenErode).

## Dependencies

`workflow/envs/annotation.yml` for `gerp2coords`; GERP++ in the `gerp` container.
