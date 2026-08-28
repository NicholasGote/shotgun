# Methods-to-script reconciliation

## Matches confirmed

- The QC script implements MetaWRAP read QC with adapter trimming and host-read
  removal, matching the sequencing QC Methods section.
- The taxonomic profiling script runs Kraken2 at a configurable confidence,
  reclassifies *Homo sapiens* in reports, then calls Bracken at read length 150;
  the filtering script removes samples and taxa below 100 reads before computing
  relative abundance. This matches the taxonomic Methods section.
- The HUMAnN script concatenates paired reads, profiles with HUMAnN/MetaPhlAn,
  and uses the stated CHOCOPhlAn index. The follow-on scripts cover pathway CPM,
  MetaCyc categories, age/hospitalization, beta diversity, and MaAsLin2.
- The ARG scripts use MAG annotation summaries and generate the resistance
  landscape figures described in the Results.

## Items requiring manuscript or workflow confirmation

1. The manuscript says the MAG phylogenetic tree was built with GTDB-Tk
   `de_novo`. The retained script instead describes a GToTree conserved
   marker-gene alignment followed by IQ-TREE; its GToTree command is currently
   commented out. The manuscript should be revised to the documented GToTree +
   IQ-TREE workflow only if that is what generated the final tree. Otherwise,
   provide the actual GTDB-Tk tree command/script and replace this workflow.
2. The single-sample MetaWRAP assembly, binning/refinement/reassembly, MAG
   selection, GTDB-Tk summary, Prodigal and DeepARG scripts are now retained in
   `scripts/pipeline/mag_reconstruction/`. They preserve the original HPC
   paths and resource settings, so they need a final clean-environment rerun
   and path audit before being claimed as turnkey reproduction scripts.
3. The HUMAnN array script refers to a local sample-list file that is excluded
   here because it contains participant-linked identifiers. Create a local list
   from approved FASTQs before rerunning.
4. Co-abundance/SparCC and qPCR-comparison analyses are described in the
   manuscript but are not part of the recommended public reproduction workflow.
   Add the final scripts and non-sensitive inputs if those analyses remain in
   the submitted manuscript.
