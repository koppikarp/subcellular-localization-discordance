# Proteome-Wide 3-Way Subcellular Localization Discordance Screen

## 1. Cohort & 2v1 Triangulation Overview
- **3-way reviewed human intersection**: **1087** canonical Swiss-Prot proteins across OpenCell (HEK293T endogenous mNG11), HPA (immunofluorescence), and grassp (pan-human MS map).
- **HEK293T MS coverage**: **1025** in `Hein_2025_HEK293_WT` (OrgIP) and **999** in `Frank_2026_HEK293` (DC); **1066** (98.1%) in at least one standalone HEK293T MS map.

### Strict Multi-Label 2v1 Classification (N=1087)
| triangulation_class | count |
| --- | --- |
| Full_3way_agreement | 847 |
| Partial_multiloc_bridge | 118 |
| HPA_only_outlier | 62 |
| grassp_only_outlier | 27 |
| OpenCell_only_outlier | 24 |
| 3way_disagreement | 9 |

### Primary Top-1 2v1 Classification (N=1087)
| triangulation_primary_class | count |
| --- | --- |
| Full_3way_agreement | 658 |
| HPA_only_outlier | 140 |
| Partial_multiloc_bridge | 97 |
| grassp_only_outlier | 97 |
| OpenCell_only_outlier | 60 |
| 3way_disagreement | 35 |

### HEK293T Confounding Control (Strict OpenCell-only Outliers, n=24)
| opencell_outlier_partition | count |
| --- | --- |
| True_candidate_tagging_artifact | 20 |
| Candidate_HEK293T_plasticity | 4 |

### grassp Assay-Type Failure Split (Strict grassp-only Outliers, n=27)
| grassp_assay_split | count |
| --- | --- |
| Both_DC_and_OrgIP_failure | 10 |
| Incomplete_HEK293T_coverage | 8 |
| OrgIP_only_failure | 3 |
| DC_only_failure | 3 |
| Neither_HEK293T_fails_panhuman_integration_only | 3 |

## 2. Highlighted Hypothesis Test Findings (q_family < 0.10)
- **B_HPA | HPA_primary_hpa_low_reliability** (Primary_HPA_vs_3wayAgree): case=78.0/140 (0.5571), bg=154.0/658 (0.234), odds_ratio=4.117, p=3.020e-13, q_fam=9.665e-12
- **B_HPA | HPA_primary_soluble_cytosolic_consensus_oc_gp** (Primary_HPA_vs_3wayAgree): case=91.0/140 (0.65), bg=230.0/658 (0.3495), odds_ratio=3.456, p=9.486e-11, q_fam=1.518e-09
- **C_grassp | GP_primary_is_peripheral_membrane** (Primary_GP_vs_3wayAgree): case=28.0/97 (0.2887), bg=58.0/658 (0.0881), odds_ratio=4.198, p=2.546e-07, q_fam=8.146e-06
- **B_HPA | HPA_primary_degree_mwu** (Primary_HPA_vs_3wayAgree): case=6.0/140 (13.0), bg=11.5/658 (26.75), rank_biserial_r=-0.252, p=2.854e-06, q_fam=3.033e-05
- **B_HPA | HPA_strict_hpa_low_reliability** (Strict_HPA_vs_3wayAgree): case=35.0/62 (0.5645), bg=230.0/847 (0.2715), odds_ratio=3.477, p=3.791e-06, q_fam=3.033e-05
- **C_grassp | GP_prim_BothFail_is_peripheral_membrane** (Primary_GP_BothFail_vs_3wayAgree): case=16.0/55 (0.2909), bg=58.0/658 (0.0881), odds_ratio=4.244, p=4.330e-05, q_fam=6.928e-04
- **B_HPA | HPA_strict_degree_mwu** (Strict_HPA_vs_3wayAgree): case=5.5/62 (11.0), bg=11.0/847 (24.0), rank_biserial_r=-0.308, p=4.890e-05, q_fam=3.130e-04
- **B_HPA | HPA_primary_is_dense_complex_subunit** (Primary_HPA_vs_3wayAgree): case=16.0/140 (0.1143), bg=172.0/658 (0.2614), odds_ratio=0.365, p=1.102e-04, q_fam=5.876e-04
- **B_HPA | HPA_primary_hpa_uncertain_only** (Primary_HPA_vs_3wayAgree): case=10.0/140 (0.0714), bg=7.0/658 (0.0106), odds_ratio=7.154, p=1.314e-04, q_fam=6.006e-04
- **C_grassp | GP_strict_BothFail_is_peripheral_membrane** (Strict_GP_BothFail_vs_3wayAgree): case=6.0/10 (0.6), bg=83.0/847 (0.098), odds_ratio=13.807, p=1.593e-04, q_fam=1.690e-03
- **C_grassp | GP_strict_is_peripheral_membrane** (Strict_GP_vs_3wayAgree): case=10.0/27 (0.3704), bg=83.0/847 (0.098), odds_ratio=5.415, p=2.113e-04, q_fam=1.690e-03
- **B_HPA | HPA_strict_is_dense_complex_subunit** (Strict_HPA_vs_3wayAgree): case=4.0/62 (0.0645), bg=210.0/847 (0.2479), odds_ratio=0.209, p=5.059e-04, q_fam=2.024e-03
- **A_OpenCell | OC_primary_all_degree_mwu** (Primary_OC_vs_3wayAgree): case=5.0/60 (11.0), bg=11.5/658 (26.75), rank_biserial_r=-0.256, p=9.922e-04, q_fam=7.703e-02
- **A_OpenCell | OC_primary_true_artifact_has_terminal_tm** (Primary_OC_TrueArtifact_vs_3wayAgree): case=12.0/44 (0.2727), bg=64.0/658 (0.0973), odds_ratio=3.480, p=1.328e-03, q_fam=7.703e-02
- **B_HPA | HPA_primary_disorder_frac_mwu** (Primary_HPA_vs_3wayAgree): case=0.059/140 (0.1501), bg=0.09775/658 (0.2396), rank_biserial_r=-0.169, p=1.427e-03, q_fam=5.073e-03
- **A_OpenCell | OC_primary_true_artifact_degree_mwu** (Primary_OC_TrueArtifact_vs_3wayAgree): case=4.5/44 (12.75), bg=11.5/658 (26.75), rank_biserial_r=-0.278, p=2.020e-03, q_fam=7.813e-02
- **A_OpenCell | OC_primary_true_artifact_has_tm** (Primary_OC_TrueArtifact_vs_3wayAgree): case=14.0/44 (0.3182), bg=93.0/658 (0.1413), odds_ratio=2.835, p=3.858e-03, q_fam=9.542e-02
- **A_OpenCell | OC_strict_true_artifact_has_nterm_tm** (Strict_OC_TrueArtifact_vs_3wayAgree): case=5.0/20 (0.25), bg=46.0/847 (0.0543), odds_ratio=5.804, p=4.571e-03, q_fam=9.542e-02
- **A_OpenCell | OC_primary_true_artifact_has_nterm_tm** (Primary_OC_TrueArtifact_vs_3wayAgree): case=8.0/44 (0.1818), bg=38.0/658 (0.0578), odds_ratio=3.626, p=5.362e-03, q_fam=9.542e-02
- **A_OpenCell | OC_strict_all_has_terminal_tm** (Strict_OC_vs_3wayAgree): case=7.0/24 (0.2917), bg=78.0/847 (0.0921), odds_ratio=4.060, p=5.758e-03, q_fam=9.542e-02
- **B_HPA | HPA_strict_in_annotated_complex** (Strict_HPA_vs_3wayAgree): case=52.0/62 (0.8387), bg=793.0/847 (0.9362), odds_ratio=0.354, p=8.411e-03, q_fam=2.692e-02
- **C_grassp | GP_prim_DCOnlyFail_is_peripheral_membrane** (Primary_GP_DCOnlyFail_vs_3wayAgree): case=5.0/15 (0.3333), bg=58.0/658 (0.0881), odds_ratio=5.172, p=8.821e-03, q_fam=5.645e-02
- **B_HPA | HPA_strict_soluble_cytosolic_consensus_oc_gp** (Strict_HPA_vs_3wayAgree): case=37.0/62 (0.5968), bg=372.0/847 (0.4392), odds_ratio=1.890, p=1.742e-02, q_fam=4.561e-02
- **B_HPA | HPA_primary_in_annotated_complex** (Primary_HPA_vs_3wayAgree): case=123.0/140 (0.8786), bg=618.0/658 (0.9392), odds_ratio=0.468, p=1.761e-02, q_fam=4.561e-02
- **B_HPA | HPA_primary_has_disordered_region** (Primary_HPA_vs_3wayAgree): case=69.0/140 (0.4929), bg=396.0/658 (0.6018), odds_ratio=0.643, p=1.853e-02, q_fam=4.561e-02
- **B_HPA | HPA_strict_consensus_condensate_oc_gp** (Strict_HPA_vs_3wayAgree): case=0.0/62 (0.0), bg=56.0/847 (0.0661), odds_ratio=0.000, p=2.720e-02, q_fam=6.216e-02
- **B_HPA | HPA_strict_hpa_uncertain_only** (Strict_HPA_vs_3wayAgree): case=4.0/62 (0.0645), bg=15.0/847 (0.0177), odds_ratio=3.825, p=3.504e-02, q_fam=7.475e-02

## 3. Sensitivity Checks (Probability & Reliability Thresholds)
| filter_name | n_total | n_Full_3way_agreement | pct_Full_3way_agreement | n_Partial_multiloc_bridge | n_OpenCell_only_outlier | pct_OpenCell_only_outlier | n_HPA_only_outlier | pct_HPA_only_outlier | n_grassp_only_outlier | pct_grassp_only_outlier | n_3way_disagreement | OR_OC_terminal_tm | p_OC_terminal_tm | OR_HPA_low_reliability | p_HPA_low_reliability | OR_GP_condensate | p_GP_condensate |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Baseline_all | 1087 | 847 | 77.92 | 118 | 24 | 2.21 | 62 | 5.7 | 27 | 2.48 | 9 | 4.06 | 0.005758083583759549 | 3.477 | 3.7906809129574155e-06 | 0.553 | 0.5633250721420894 |
| grassp_prob_gt_0.7 | 765 | 635 | 83.01 | 66 | 12 | 1.57 | 41 | 5.36 | 9 | 1.18 | 2 | 7.532 | 0.0027728466057745046 | 3.825 | 7.1841242928235e-05 | 1.459 | 0.6472149518044108 |
| grassp_prob_gt_0.8 | 496 | 438 | 88.31 | 31 | 6 | 1.21 | 16 | 3.23 | 5 | 1.01 | 0 | 6.565 | 0.06658291536047921 | 8.274 | 8.086914392197011e-05 | 2.283 | 0.3206323026386214 |
| HPA_Enhanced_or_Supported | 753 | 617 | 81.94 | 71 | 14 | 1.86 | 27 | 3.59 | 17 | 2.26 | 7 | 6.586 | 0.003871450832267055 | nan | 1.0 | 0.381 | 0.4907994254976635 |
| Combined_gp_gt_0.7_and_HPA_EnhSup | 550 | 476 | 86.55 | 41 | 8 | 1.45 | 18 | 3.27 | 6 | 1.09 | 1 | 22.374 | 0.00010858305386970048 | nan | 1.0 | 0.933 | 1.0 |

## 4. Multi-Localization Asymmetry
| section | metric | n | mean | median | pct_multiloc_ge2 | details |
| --- | --- | --- | --- | --- | --- | --- |
| modality_cardinality | OpenCell_raw_concepts | 1087 | 1.6035 | 1.0 | 48.94 | count_ge2=532 |
| modality_cardinality | OpenCell_core_compartments | 1087 | 2.0028 | 2.0 | 54.65 | count_ge2=594 |
| modality_cardinality | HPA_raw_concepts | 1087 | 1.9476 | 2.0 | 64.03 | count_ge2=696 |
| modality_cardinality | HPA_core_compartments | 1087 | 2.2723 | 2.0 | 67.16 | count_ge2=730 |
| modality_cardinality | grassp_raw_concepts | 1087 | 1.3054 | 1.0 | 27.23 | count_ge2=296 |
| modality_cardinality | grassp_core_compartments | 1087 | 1.3054 | 1.0 | 27.23 | count_ge2=296 |
| pairwise_asymmetry_raw_concepts | OpenCell_vs_HPA | 1087 | -0.3441 | nan | -15.09 | wilcoxon_p=1.708e-25; OpenCell_only_multiloc=138; HPA_only_multiloc=302; mcnemar_p=7.804e-15 |
| pairwise_asymmetry_raw_concepts | OpenCell_vs_grassp | 1087 | 0.2981 | nan | 21.71 | wilcoxon_p=4.837e-28; OpenCell_only_multiloc=371; grassp_only_multiloc=135; mcnemar_p=1.512e-25 |
| pairwise_asymmetry_raw_concepts | HPA_vs_grassp | 1087 | 0.6421 | nan | 36.8 | wilcoxon_p=1.912e-70; HPA_only_multiloc=474; grassp_only_multiloc=74; mcnemar_p=3.844e-65 |
| dual_localization_pairs | Nucleus + Cytoplasm/Cytosol | 412 | nan | nan | nan | OC=238, HPA=247, grassp=111, union_any=412 |
| dual_localization_pairs | Mitochondrion + Cytoplasm/Cytosol | 14 | nan | nan | nan | OC=2, HPA=12, grassp=1, union_any=14 |
| dual_localization_pairs | ER + Golgi | 20 | nan | nan | nan | OC=11, HPA=7, grassp=7, union_any=20 |
| dual_localization_pairs | Nucleus + Nucleolus | 145 | nan | nan | nan | OC=35, HPA=104, grassp=60, union_any=145 |
