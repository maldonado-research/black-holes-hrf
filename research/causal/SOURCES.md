# Evidence and related work · 13 December 2026

## What was checked

The [December 13 creator inventory](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/8b58ab6441a969ed65366b24c33c1abad835b7e5/checkpoint_2026_12_13/response/INVENTORY.json) captures a Zenodo search completed at 18:36 UTC. We checked all version identifiers in that file, their series assignments and the listed latest version in each series against the membership lists. We also checked the SHA-256 of its [December 12 baseline](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/8b58ab6441a969ed65366b24c33c1abad835b7e5/checkpoint_2026_12_12/coherent/ARCHIVE.json). All 149 earlier IDs remained in their previous series. The later file contains 165 distinct IDs, 155 marked as matching the ORCID and ten matched by name alone. A name match is insufficient for attribution.

| Series | Versions listed | Version listed at capture |
|---|---:|---|
| HDblast | 107 | [25160852](https://zenodo.org/records/25160852) |
| Unified theory | 14 | [25135889](https://zenodo.org/records/25135889) |
| TMD methods | 19 | [25135974](https://zenodo.org/records/25135974) |
| HDblast static scalar companion | 2 | [23111008](https://zenodo.org/records/23111008) |
| TMD software | 6 | [22398093](https://zenodo.org/records/22398093) |
| AntiMatter | 4 | [22400470](https://zenodo.org/records/22400470) |
| DMDE | 5 | [22399940](https://zenodo.org/records/22399940) |
| Black Holes | 6 | [22400638](https://zenodo.org/records/22400638) |
| Faster-than-light audit | 2 | [20218030](https://zenodo.org/records/20218030) |

This is a dated inventory check. Later project READMEs already reference additional releases. Direct live Zenodo and literature queries were unavailable for this note. Technical reading was selective. The calculations here use only the stated synthetic parameters and no external event files.

## Methods that informed the tests

* [D-Blast 3 calibration summary](https://github.com/maldonado-research/HDblast/blob/4007a7371ce9f761177281ea1f18c2a2ce7cbb3c/research/HDBLAST_RECIPROCAL_PREPARATION_20261118/PORTFOLIO.md) and [the associated study](https://doi.org/10.5281/zenodo.22287013) distinguish rank in registered coordinates from precision in physical units. That distinction motivates the separate absolute and relative calibration checks. The determinant and singular values from the shell calculation are inapplicable here.
* [HDblast tensor echo](https://github.com/maldonado-research/HDblast/tree/4007a7371ce9f761177281ea1f18c2a2ce7cbb3c/research/HDBLAST_TENSOR_ECHO_20261212) swaps the incident stress while holding a propagation comparison fixed. This inspired the [common-source bound](ANGULAR.md#what-if-both-hypotheses-share-a-source) and the input-swap test. Its [finite-channel calculation](https://github.com/maldonado-research/HDblast/blob/4007a7371ce9f761177281ea1f18c2a2ce7cbb3c/research/HDBLAST_FINITE_CHANNEL_20261213/channel.md) also distinguishes source duration, propagation time and stored energy.
* [Millennium Prize Problems](https://github.com/maldonado-research/Millennium-Prize-Problems/blob/ef7de905cfd5d50114601c6a39d0af5fc0f6029a/docs/SPECTRAL_DUAL_CERTIFICATES.md) bounds signs over continuous cells by Bernstein coefficients. We apply that method to the angular inequality after clearing positive denominators.
* [Unified theory sensor control](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/8b58ab6441a969ed65366b24c33c1abad835b7e5/checkpoint_2026_12_13/response/SENSOR.md) separates a measurement lag from a physical response. The [retarded scalar example](https://github.com/maldonado-research/faster-than-light/blob/65c0e6b0ac60f20e43e3992584d73d27d77b13c3/docs/COUPLED_SCALAR_RESPONSE.md) distinguishes a causal front from a detectable amplitude. We specify a finite input and allow the response to ring after it ends.
* [AntiMatter transport](https://github.com/maldonado-research/AntiMatter/tree/69c01f5e3fb6567933383cbaca8b1760371c34d8/research/rounds/2026-10-01_transport_gate) compares signed histories under different solution methods. Here we integrate complex finite pulses independently of the frequency construction. The [DMDE frozen-pair comparison](https://github.com/maldonado-research/dmde-research/blob/34c6347fab1018f9e4bd707c5270270bbabe5ba6/provider/docs/DMDE_v0920_FROZEN_PAIR_DIFFERENTIAL_RESPONSE_RESULT.md) highlights the distinction between a paired change and an isolated cause.
* [TMD's optimization check](https://github.com/maldonado-research/TMD/blob/05e81e87f455dbb4e65fdc21894b5869eb5fbe48/research/harvest_forecasts/MATH.md) is an example of bounding a residual objective gap. Its concave argument cannot simply be applied to a normalized complex field. The separate matrix test here directly bounds all admitted field pairs.

## Black-hole literature and code

The [v72 source list](../v72/SOURCES.md) identifies [the upstream filter revision](https://github.com/Sizheng-Ma/qnm_filter/blob/55f14436d4ea510b71754b95da9701009e8a1c12/qnm_filter/Network.py#L218-L299). Its frequency-domain filter, time truncation and covariance calculation illustrate why cutting a detector record to a finite window does not make the physical source compact in time. See also [Ma and collaborators on quasinormal-mode filters](https://doi.org/10.1103/PhysRevD.106.084036).

The [Black Hole Perturbation Toolkit bibliography](https://github.com/BlackHolePerturbationToolkit/BlackHolePerturbationToolkit.github.io/blob/b20050ade9d38aed82b29ae4d53359f217c521e7/_data/papers.yml) identifies follow-up reading for a driven exterior problem. We checked the citations, without relying on paper results.

* [Longo Micchi and Chirenti on orbital differences and rotation in echo models](https://doi.org/10.1103/PhysRevD.101.084010).
* [Vaswani and collaborators on a time-domain Teukolsky framework with a particle source](https://doi.org/10.1103/2t8s-g9h3), listed in 2026.
* [Aruquipa and Casals on Schwarzschild Green functions](https://arxiv.org/abs/2603.07747), listed in 2026.

None of the other projects supplies a physical coupling to this scalar port or independent evidence for HRF. These comparisons do not establish literature priority.
