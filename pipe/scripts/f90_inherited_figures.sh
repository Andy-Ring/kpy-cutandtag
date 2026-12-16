#!/usr/bin/env bash
# Redraw the figures inherited from V6.7–V6.9 with their original plotting scripts, from the released legacy tables.
# The scripts expect the original folder layout, so a temporary root of links is built first.
set -euo pipefail
cd "$(dirname "$0")/.."
T=inputs/legacy_figure_tables; R=outputs/inherited_root; O=outputs/inherited_figures
rm -rf "$R" "$O"; mkdir -p "$R/muse_repro_audit/reproducibility-package-v6.5/regenerated-tables/Figure_1" "$R/muse_repro_audit/reproducibility-package-v6.5/regenerated-tables/Figure_3" "$R/muse_repro_audit/reproducibility-package-v6.5/regenerated-tables/Figure_4" "$R/Kpy_V6_8" "$R/Kpy_V6_7" "$O"
A=$(pwd)
ln -s "$A/$T/V6_9_diagnostics" "$R/Kpy_V6_9_diagnostics"
ln -s "$A/$T/V6_9_sequence_audit" "$R/Kpy_V6_9_sequence_audit"
ln -s "$A/$T/V6_9_pathway_and_controls" "$R/Kpy_V6_9_integration"
ln -s "$A/$T/V6_8_published_data" "$R/Kpy_V6_8/phase_ix"
cp "$T/V6_5_reproducibility_tables/replicate_correlations.csv" "$R/muse_repro_audit/reproducibility-package-v6.5/regenerated-tables/Figure_1/"
cp "$T/V6_5_reproducibility_tables/Figure_3/continuous_landscape.csv" "$R/muse_repro_audit/reproducibility-package-v6.5/regenerated-tables/Figure_3/"
cp "$T/V6_5_reproducibility_tables/Figure_4/keratinization_genes.csv" "$R/muse_repro_audit/reproducibility-package-v6.5/regenerated-tables/Figure_4/"
cp "$T/V6_5_reproducibility_tables/Figure_4/signal_and_region_sensitivity.csv" "$R/muse_repro_audit/reproducibility-package-v6.5/regenerated-tables/Figure_4/"
cp "$T"/V6_7_computational_addendum/*.csv "$R/Kpy_V6_7/"
python3 -I scripts/inherited/v6_7_plot.py --out "$R/Kpy_V6_7"            # writes Figure_6.png (manuscript Figure 4)
python3 -I scripts/inherited/v6_9_plot_revision_replay.py --root "$R" --out "$O"
cp "$R/Kpy_V6_7/Figure_6.png" "$O/V6_7_Figure_6.png"
