#!/bin/tcsh
#$ -cwd
#$ -j y

# Two beads on the two sides of a closed vesicle, with the Coverage energy: bead 0 is OUTSIDE (the membrane invaginates around it, "outside": 1) and bead 1 is INSIDE (an outward
# bulge wraps it, "outside": -1), the membrane runs between them. The same chain as the outside and the inside batches (Mem_two_vesicle_up.sh section 4, Mem_two_inside_vesicle_up.sh):
# one sbatch job per curve u(s): a cold start at a bead distance of 6 D_p (D_p = 2 a = 1) with the beads frozen, both tangent to the same sphere (one from outside, one from inside),
# then the straight (chord) distance between the bead centres goes 5.8 ... 1.0 and back (Run_two_vesicle_chain.py, the beads frozen), warm-starting every separation from the previous one.
# The surface tensions are those of the panel of the outside batch: 0, 0.02 and 1 (kappa/a^2 units of the Surface_tension energy, KB 42).
# Results: ../Results/WrappingTwoInsideOutsideVesicle/<chain>/link*/ ; afterwards
#   python3 Analyze_two_chains.py --root ../Results/WrappingTwoInsideOutsideVesicle --pattern 'TwoInteraction_*' --tag SurfaceTension
# (the analysis folder goes next to the chains: ../Results/WrappingTwoInsideOutsideVesicle/two_beads_analysis_SurfaceTension), and the panel with
#   python3 Figures_two_vesicle.py --system inside_outside bending total
# Needs a build of main_cluster with the Coverage energy for beads inside (Bead::side); an older build refuses the config when it loads.
# Units: bead radius 0.5, kappa = KB/2 = 21; the vesicle has R_v = 6.25.

set Batch_Tag = "WrappingTwoInsideOutsideVesicle"

foreach rep ( 0 )
foreach cov ( 0.9 )
foreach sigma ( 0.0 0.02 1.0 )

set Tag = "TwoInteraction_r_0.5_coverage_${cov}_tension${sigma}_replica_${rep}_SurfaceTension"
python3 Create_subjob_two_vesicle.py --batch_tag ${Batch_Tag}/${Tag} --unique_tag ${Batch_Tag}_${Tag} --mixed --area tension --sigma ${sigma} --replica ${rep} --switch "100, 25000" --wrap coverage --cov ${cov} --KB 42 --KV 4200000.0 --radius 0.5 --Kcov 5000 --Rv 6.25 --distance chord --d_cold 6.0
sbatch ../Subjobs/${Batch_Tag}_${Tag}_subjob
end
end
end
