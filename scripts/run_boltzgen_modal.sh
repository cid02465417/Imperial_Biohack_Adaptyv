#!/usr/bin/env bash
# Drive the BoltzGen design runs on Modal for both Gc epitopes, in both formats.
#
# Follows the escalation CLAUDE.md asks for: warm -> check -> smoke -> a small
# probe -> the full run. Each stage is a separate invocation so you can stop
# between them; nothing here is fire-and-forget.
#
#   scripts/run_boltzgen_modal.sh warm    # CPU, caches ~6 GB of weights. No GPU needed.
#   scripts/run_boltzgen_modal.sh check   # CPU, `boltzgen check` on all 4 specs. No GPU needed.
#   scripts/run_boltzgen_modal.sh smoke   # cheap GPU sanity check
#   scripts/run_boltzgen_modal.sh probe   # 20 designs per spec
#   scripts/run_boltzgen_modal.sh full    # 400 designs per spec
#
# Requires an authenticated Modal client AND, for smoke/probe/full, a payment
# method on the Modal account - the free tier refuses every GPU class.
#
# GPU class is overridable:  GC_GPU=L4 scripts/run_boltzgen_modal.sh probe
set -euo pipefail

cd "$(dirname "$0")/.."
MODAL="${MODAL:-.venv-modal/bin/modal}"
APP=modal_apps/boltzgen_design.py
SCAFFOLDS=data/scaffolds/nanobody

# site|spec|protocol|scaffold-dir
#
# Miniproteins target the best 22 A sub-patch of each epitope; nanobodies
# target the whole site, because a VHH paratope covers ~28 A and so can reach
# ~82% of epitope 1 against a miniprotein's ~60%. That split is the geometric
# argument in CLAUDE.md, applied rather than guessed.
# The trailing field is --inverse-fold-avoid. "C" keeps free cysteines out of
# the miniproteins (expression liability in cell-free, Adaptyv's first gate);
# nanobody-anything already avoids C by default, and the scaffolds' structural
# cysteines are fixed residues so they survive either way.
RUNS=(
  "ep1_mini|specs/5ljz_subpatch.yaml|protein-anything||C"
  "ep2_mini|specs/5ljz_ep2_subpatch.yaml|protein-anything||C"
  "ep1_nb|specs/5ljz_full_nb.yaml|nanobody-anything|${SCAFFOLDS}|"
  "ep2_nb|specs/5ljz_ep2_full_nb.yaml|nanobody-anything|${SCAFFOLDS}|"
)

run_designs () {
  local n="$1" budget="$2" tag="$3"
  for entry in "${RUNS[@]}"; do
    IFS='|' read -r site spec protocol scaf avoid <<<"$entry"
    echo "=== ${site} (${tag}): ${n} designs, ${protocol}, ${spec} ==="
    # `::main` is required: the app defines two local entrypoints (main and
    # check_all), so a bare `modal run <app>` is ambiguous and exits 1.
    local args=(run "$APP::main"
      --spec "$spec"
      --run-name "${site}_${tag}"
      --num-designs "$n"
      --budget "$budget"
      --protocol "$protocol"
      --target data/target/5LJZ.cif
      --out-csv "designs/gen_${site}.csv")
    [ -n "$scaf" ] && args+=(--scaffold-dir "$scaf")
    [ -n "$avoid" ] && args+=(--inverse-fold-avoid "$avoid")
    # Modal rate-limits app creation: launching all four at once returns
    # RESOURCE_EXHAUSTED ("App create rate limit exceeded") and silently drops
    # a run. If you parallelise these yourself, stagger the starts.
    "$MODAL" "${args[@]}"
  done
}

case "${1:-}" in
  warm)  GC_GPU=none "$MODAL" run "$APP"::warm ;;
  check) GC_GPU=none "$MODAL" run "$APP"::check_all ;;
  smoke) "$MODAL" run "$APP"::smoke ;;
  probe) run_designs 20 20 probe ;;
  full)  run_designs 400 100 full ;;
  *) echo "usage: $0 {warm|check|smoke|probe|full}" >&2; exit 2 ;;
esac
