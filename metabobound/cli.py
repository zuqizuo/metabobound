import argparse
import hashlib
import json
import platform
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from .core import AssignmentModel, IonAssignmentModel, pathway_test, feature_scores
from . import __version__


def main():
    ap = argparse.ArgumentParser(description="Annotation-constrained pathway sensitivity analysis")
    ap.add_argument("--matrix", required=True, help="CSV: sample_id followed by neutral-group columns")
    ap.add_argument("--metadata", required=True, help="CSV: sample_id,condition (0/1); optional subject")
    ap.add_argument("--candidates", required=True, help="CSV: group,metabolite")
    ap.add_argument("--pathways", required=True, help="CSV: pathway,metabolite")
    ap.add_argument("--out", required=True)
    ap.add_argument("--permutations", type=int, default=999)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--paired", action="store_true")
    ap.add_argument("--ion-model", action="store_true",help="Allow several ions per metabolite")
    ap.add_argument("--normalize-multiplicity",action="store_true",help="Freeze inverse candidate-degree weights")
    ap.add_argument("--strata",help="Metadata column defining unpaired permutation strata")
    ap.add_argument("--envelope",choices=['coherent','separate'],default='coherent')
    ap.add_argument("--priority-pathway", help="Compute single-identification priorities for this pathway")
    args = ap.parse_args()
    matrix = pd.read_csv(args.matrix, index_col=0)
    metadata = pd.read_csv(args.metadata, index_col=0)
    cand, pw = pd.read_csv(args.candidates), pd.read_csv(args.pathways)
    if not matrix.index.is_unique or not metadata.index.is_unique or not matrix.columns.is_unique:
        raise ValueError("Duplicate sample or group identifiers")
    if set(matrix.index) != set(metadata.index):
        raise ValueError("Matrix and metadata sample IDs differ")
    if metadata.isna().any().any() or cand.isna().any().any() or pw.isna().any().any():
        raise ValueError("Missing metadata/candidate/pathway values")
    metadata = metadata.loc[matrix.index]
    candidates = cand.groupby("group", sort=False)["metabolite"].apply(list).to_dict()
    if set(candidates) != set(matrix.columns):
        raise ValueError("Candidate groups must exactly match matrix columns")
    candidates = {g: candidates[g] for g in matrix.columns}
    model = (IonAssignmentModel if args.ion_model else AssignmentModel)(candidates,
                normalize_multiplicity=args.normalize_multiplicity)
    pathways = pw.groupby("pathway", sort=False)["metabolite"].apply(list).to_dict()
    blocks = metadata["subject"].to_numpy() if args.paired else None
    rows, witnesses = pathway_test(model, matrix.to_numpy(), metadata.condition.to_numpy(), pathways,
                                   args.permutations, args.seed, blocks,
                                   strata=metadata[args.strata].to_numpy() if args.strata else None,
                                   envelope=args.envelope)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(out/"pathways.csv", index=False)
    (out/"witnesses.json").write_text(json.dumps(witnesses, indent=2), encoding="utf-8")
    if args.priority_pathway:
        scores = feature_scores(matrix.to_numpy(), metadata.condition.to_numpy(), blocks)
        priorities = model.priorities(scores, pathways[args.priority_pathway])
        (out/"identification_priorities.json").write_text(json.dumps(priorities, indent=2), encoding="utf-8")
    files = {k: getattr(args, k) for k in ("matrix", "metadata", "candidates", "pathways")}
    provenance = dict(version=__version__, python=platform.python_version(), numpy=np.__version__,
                      scipy=scipy.__version__, pandas=pd.__version__, arguments=vars(args),
                      sha256={k: hashlib.sha256(Path(v).read_bytes()).hexdigest() for k,v in files.items()},
                      score="squared studentized contrast, optional frozen candidate-degree weights, fixed pathway denominator",
                      hypothesis="self-contained sharp label-exchangeability null for pathway measurements",
                      candidate_requirement="Fixed chemical graph; true mapping included under the selected ion or injective model",
                      annotation_model="independent_ions" if args.ion_model else "injective_groups",
                      core_sha256=hashlib.sha256(Path(__file__).with_name('core.py').read_bytes()).hexdigest())
    (out/"provenance.json").write_text(json.dumps(provenance, indent=2), encoding="utf-8")
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    main()
