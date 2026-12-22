# NWT20_SCRATCH = any empty scratch folder; CLASS source and the unpatched binary sit beside the repository in _external_data
export NWT20_BUILD=$NWT20_SCRATCH/cls PYTHONDONTWRITEBYTECODE=1
export NWT20_VANILLA=$(cd "$(git rev-parse --show-toplevel)/.." && pwd)/_external_data/class_aest_build_2026_10_22/class_vanilla/class
