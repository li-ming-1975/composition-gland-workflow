# screening cards

| gene | composition | effect/MDE | signs | verdict |
|---|---|---|---|---|
| CPSF2 | FAIL 0.745 | 0.68 (GSE127952) | 2/3 | FAIL |
| HERPUD1 | FAIL 1.457 | 0.24 (GSE127952) | 2/3 | FAIL |
| KLHL9 | FAIL 0.632 | 0.44 (GSE154926) | 2/3 | FAIL |
| POU6F1 | FAIL 0.568 | 0.24 (GSE23117) | 2/3 | FAIL |
| XDH | PASS 1.191 | 0.55 (GSE127952) | 1/3 | FAIL |

Checks: composition = composition-only predicted fold change falls inside 0.80 to 1.25, so composition alone cannot produce the observed change, and the item is UNRESOLVED when a supplied interval reaches past either edge of the band; effect/MDE = largest observed standardised difference divided by the minimum detectable effect of its cohort, pass at 1.00 or above; signs = observed coefficient keeps its sign in every cohort. A failure on effect/MDE or on signs settles the card, because neither item depends on deconvolution.

0 of 5 cards pass all three checks; 5 fail, 0 are unresolved on composition, 0 are incomplete.
- CPSF2: composition_term_0.74_fold; effect_0.68_of_mde; sign_in_2_of_3_cohorts
- HERPUD1: composition_term_1.46_fold; effect_0.24_of_mde; sign_in_2_of_3_cohorts
- KLHL9: composition_term_0.63_fold; effect_0.44_of_mde; sign_in_2_of_3_cohorts
- POU6F1: composition_term_0.57_fold; effect_0.24_of_mde; sign_in_2_of_3_cohorts
- XDH: effect_0.55_of_mde; sign_in_1_of_3_cohorts
