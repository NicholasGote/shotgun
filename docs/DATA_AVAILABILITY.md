# Data and code release plan

This repository is the code release for the shotgun metagenomics manuscript.
It is not the primary repository for raw sequencing reads or participant-level
clinical data.

## Dataset map

| Dataset or file family | Supports | Public repository status | Required action |
| --- | --- | --- | --- |
| Raw FASTQ reads | Upstream read QC and taxonomic profiling | Not included in this code release | Raw reads are external inputs and are not required for the table-based 136-sample reruns documented here. |
| Latest JCVI metadata and barcode-linked records | Sample matching, Table 1 and covariate models | Not included in GitHub | Use `JCVI_Metadata_CapeTown_shipment2_FTD_results.csv` as the authoritative metadata source through the approved controlled-access route. |
| `analysis_metadata_LRTI136.csv` | Final 136-sample covariates | Derived locally | Generate it from the latest JCVI metadata with `scripts/pipeline/common/prepare_analysis_metadata.R`. |
| 136-sample species table | Figures 1-6 and species statistics | Not included here by default | Deposit an anonymised analysis-ready version or provide controlled access; record the stable identifier. |
| HUMAnN pathway table | Figure 10 and functional statistics | Not included here by default | Deposit the analysis-ready table or a stable controlled-access record. |
| MAG FASTA files and MAG summaries | Figure 7 and MAG/ARG analyses | Confirm release permissions | Deposit in a suitable archive or include a stable repository record. |
| Figure source data and audit tables | Verification of plotted results | Can be included only after privacy review | Map each file to exact figure/table panels and add a licence or access condition. |
| This code repository | All custom processing and plotting | GitHub plus archived release | Create a tagged release and archive it in a DOI-minting repository such as Zenodo. |

## Ready-to-paste manuscript text after identifiers are confirmed

### Data Availability

“The table-based analyses reported here use the final 136-sample LRTI species,
pathway and MAG tables together with the latest JCVI metadata file,
`JCVI_Metadata_CapeTown_shipment2_FTD_results.csv`. Participant-linked clinical
metadata and barcode mappings are not included in the code repository. The
authoritative metadata file and its controlled-access procedure are maintained
by the data owner; the final 136-sample analysis metadata are generated locally
with the documented preparation script.”

### Code Availability

“The custom code used to generate the analyses and figures is available at
[GitHub repository URL], archived at [DOI or permanent release identifier]. The
repository contains the final 136-sample workflow, environment specification,
Slurm wrappers, figure source-data mappings and reproducibility instructions.”

The metadata access procedure and responsible data owner should be named in
the manuscript if the journal requests a fully operational controlled-access
route. Do not describe participant-linked data as available on GitHub.

## Release checks

- Provide a separate Data Availability section and a separate Code Availability
  section in the manuscript.
- Make the minimum dataset needed to interpret and verify the central claims
  accessible through a stable repository or a precisely described controlled
  route.
- Share custom code with editors and reviewers on request and archive the final
  release with a persistent identifier.
- State restrictions, access conditions and responsible access route for human
  data.
- Confirm that any URLs used for the metadata access route resolve.
