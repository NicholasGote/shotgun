# Shared taxon colours used across all manuscript figures.
feature_colors <- c(
  "Moraxella catarrhalis" = "#1f78b4",
  "Moraxella nonliquefaciens" = "#6baed6",
  "Lwoffella lincolnii" = "#a6cee3",
  "Haemophilus influenzae" = "#33a02c",
  "Ornithobacterium hominis" = "#b2df8a",
  "Streptococcus pneumoniae" = "#e31a1c",
  "Streptococcus thalassemiae" = "#FF6699",
  "Neisseria cinerea" = "#990000",
  "Dolosigranulum pigrum" = "#fb9a99",
  "Corynebacterium propinquum" = "#ff7f00",
  "Corynebacterium pseudodiphtheriticum" = "#ffcc33",
  "Corynebacterium accolens" = "#8c510a",
  "Staphylococcus aureus" = "#CC99FF",
  "Staphylococcus epidermidis" = "#330066",
  "Porphyromonas sp. HMT 930" = "#CCCCFF"
)

# Use the first listed species colour as the shared genus colour so that
# species from the same genus are visually grouped consistently.
feature_genus_colors <- c(
  Moraxella = feature_colors[["Moraxella catarrhalis"]],
  Lwoffella = feature_colors[["Lwoffella lincolnii"]],
  Haemophilus = feature_colors[["Haemophilus influenzae"]],
  Ornithobacterium = feature_colors[["Ornithobacterium hominis"]],
  Streptococcus = feature_colors[["Streptococcus pneumoniae"]],
  Neisseria = feature_colors[["Neisseria cinerea"]],
  Dolosigranulum = feature_colors[["Dolosigranulum pigrum"]],
  Corynebacterium = feature_colors[["Corynebacterium propinquum"]],
  Staphylococcus = feature_colors[["Staphylococcus aureus"]],
  Porphyromonas = feature_colors[["Porphyromonas sp. HMT 930"]]
)
