# Key expected results used for regression checking

The public workflow is considered successfully reproduced when the final scripts complete without error and the following key values are recovered within the small numerical tolerances encoded in `scripts/99_verify_expected_results.R`.

- Control-state cage-level Bray–Curtis PERMANOVA: R² ≈ 0.533, P = 0.0001.
- Global cage-level Bray–Curtis PERMANOVA: Facility R² ≈ 0.3317; Treatment R² ≈ 0.2051; Facility × Treatment R² ≈ 0.1478.
- Response-vector cosine analysis after final taxonomic filtering: mean A-vs-SPF ≈ 0.632; mean SPF-vs-SPF ≈ 0.825; contrast ≈ 0.193.
- Primary family-level Facility × Treatment mixed models: 0 families at FDR q < 0.05; minimum q ≈ 0.0584.
- Control-state Facility A compositional-distinctiveness contrast: ≈ 19.50 Aitchison units.
- Cage-level observed ASV richness: Facility F ≈ 9.039, P ≈ 6.17e-05; Treatment P ≈ 0.308; Facility × Treatment P ≈ 0.0794.
- Cage-level Shannon diversity: Facility F ≈ 7.06, P ≈ 0.00035; Treatment P ≈ 0.767; Facility × Treatment P ≈ 0.158.
- Aitchison remodeling magnitude vs standardized day-62 relative-weight effect: Spearman rho ≈ -0.086, P ≈ 0.872.
- Aitchison remodeling magnitude vs proportional suppression of Control weight gain: rho ≈ -0.257, P ≈ 0.623.
