import csv
import argparse
from collections import defaultdict

GENUS_COLORS = [
    "#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e",
    "#e6ab02", "#a6761d", "#666666", "#1f78b4", "#b2df8a",
    "#fb9a99", "#fdbf6f", "#cab2d6", "#ffff99"
]

def read_shared_genus_colors(path):
    if not path:
        return {}
    colors = {}
    with open(path, encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            genus = (row.get("genus") or "").strip()
            color = (row.get("genus_color") or row.get("color") or "").strip()
            if genus and color:
                colors[genus] = color
    return colors


def read_arg_label_dictionary(path):
    if not path:
        return {}
    delimiter = "\t" if str(path).lower().endswith(".tsv") else ","
    with open(path, encoding="utf-8-sig", newline="") as handle:
        return {
            (row.get("ARG") or "").strip(): (row.get("ARG_display") or row.get("ARG") or "").strip()
            for row in csv.DictReader(handle, delimiter=delimiter)
            if (row.get("ARG") or "").strip()
        }

def get_genus(species):
    species = species.strip()

    if not species:
        return "Unknown"

    first_token = species.split()[0]

    # Examples:
    # Haemophilus influenzae -> Haemophilus
    # Moraxella_C something -> Moraxella
    # Prevotella;s -> Prevotella
    # Corynebacterium;s -> Corynebacterium
    # F0040;s -> F0040
    genus = first_token.split(";")[0]
    genus = genus.split("_")[0]

    return genus or "Unknown"

def arg_count_category(n):
    if n == 0:
        return "0", "#d9d9d9"
    elif n <= 5:
        return "1-5", "#91bfdb"
    elif n <= 10:
        return "6-10", "#ffffbf"
    elif n <= 20:
        return "11-20", "#fc8d59"
    else:
        return ">20", "#d73027"

def generate_itol_annotations(
    input_csv_path,
    labels_output="itol_labels.txt",
    arg_bar_output="itol_arg_bar.txt",
    arg_strip_output="itol_arg_count_colorstrip.txt",
    genus_strip_output="itol_genus_colorstrip.txt",
    shared_color_map=None,
    arg_names_output="itol_arg_names.txt",
    exclude_arg_types=None,
    arg_label_dictionary=None
):
    bin_to_species = {}
    bin_to_genus = {}
    bin_to_args = defaultdict(set)

    print(f"Reading data: {input_csv_path}")
    excluded_types = {x.strip().lower() for x in (exclude_arg_types or []) if x.strip()}
    display_names = read_arg_label_dictionary(arg_label_dictionary)
    arg_count_label = "Unique classified ARG count" if excluded_types else "Unique ARG count"

    with open(input_csv_path, mode="r", encoding="utf-8-sig", newline="") as file:
        reader = csv.DictReader(file)

        required_columns = {"Bin", "Species", "ARG"}
        if not reader.fieldnames or not required_columns.issubset(reader.fieldnames):
            raise ValueError(f"Input CSV must contain columns: {required_columns}")

        for row in reader:
            bin_id = row["Bin"].strip()
            species = row["Species"].strip()
            arg = row["ARG"].strip()
            arg_type = (row.get("ARG_type") or "").strip().lower()

            if arg_type in excluded_types:
                continue

            if not bin_id:
                continue

            if bin_id not in bin_to_species:
                bin_to_species[bin_id] = species or bin_id

            if bin_id not in bin_to_genus:
                bin_to_genus[bin_id] = get_genus(species)

            if arg:
                bin_to_args[bin_id].add(arg)

    bins = sorted(bin_to_species.keys())

    genera = sorted(set(bin_to_genus.values()))
    shared_colors = read_shared_genus_colors(shared_color_map)
    genus_to_color = {genus: shared_colors.get(genus, GENUS_COLORS[i % len(GENUS_COLORS)]) for i, genus in enumerate(genera)}

    # Full ARG names per MAG are provided as a separate iTOL text-label dataset.
    with open(arg_names_output, mode="w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        f.write("LABELS\nSEPARATOR COMMA\nDATA\n")
        for bin_id in bins:
            arg_names = "; ".join(sorted(display_names.get(arg, arg) for arg in bin_to_args[bin_id])) or "No classified ARG detected"
            writer.writerow([bin_id, f"{bin_to_species[bin_id]} | {arg_names}"])

    # 1. Labels
    with open(labels_output, mode="w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        f.write("LABELS\n")
        f.write("SEPARATOR COMMA\n")
        f.write("DATA\n")

        for bin_id in bins:
            species = bin_to_species[bin_id]
            arg_count = len(bin_to_args[bin_id])
            writer.writerow([bin_id, f"{species} | classified ARGs: {arg_count}"])

    # 2. Genus color strip
    with open(genus_strip_output, mode="w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)

        f.write("DATASET_COLORSTRIP\n")
        f.write("SEPARATOR COMMA\n")
        f.write("DATASET_LABEL,Genus\n")
        f.write("COLOR,#000000\n")
        f.write("STRIP_WIDTH,40\n")
        f.write("MARGIN,5\n")

        f.write("LEGEND_TITLE,Genus\n")
        f.write("LEGEND_SHAPES," + ",".join(["1"] * len(genera)) + "\n")
        f.write("LEGEND_COLORS," + ",".join(genus_to_color[g] for g in genera) + "\n")
        f.write("LEGEND_LABELS," + ",".join(genera) + "\n")

        f.write("DATA\n")

        for bin_id in bins:
            genus = bin_to_genus[bin_id]
            color = genus_to_color[genus]
            writer.writerow([bin_id, color, genus])

    # 3. ARG count category color strip
    with open(arg_strip_output, mode="w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)

        f.write("DATASET_COLORSTRIP\n")
        f.write("SEPARATOR COMMA\n")
        f.write("DATASET_LABEL,Classified ARG count category\n")
        f.write("COLOR,#000000\n")
        f.write("STRIP_WIDTH,35\n")
        f.write("MARGIN,5\n")

        f.write("LEGEND_TITLE," + arg_count_label + "\n")
        f.write("LEGEND_SHAPES,1,1,1,1,1\n")
        f.write("LEGEND_COLORS,#d9d9d9,#91bfdb,#ffffbf,#fc8d59,#d73027\n")
        f.write("LEGEND_LABELS,0,1-5,6-10,11-20,>20\n")

        f.write("DATA\n")

        for bin_id in bins:
            arg_count = len(bin_to_args[bin_id])
            label, color = arg_count_category(arg_count)
            writer.writerow([bin_id, color, label])

    # 4. ARG bar chart
    with open(arg_bar_output, mode="w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)

        f.write("DATASET_SIMPLEBAR\n")
        f.write("SEPARATOR COMMA\n")
        f.write("DATASET_LABEL," + arg_count_label + "\n")
        f.write("COLOR,#2b8cbe\n")
        f.write("WIDTH,120\n")
        f.write("BORDER_WIDTH,0\n")
        f.write("SHOW_VALUE,1\n")

        f.write("LEGEND_TITLE," + arg_count_label + "\n")
        f.write("LEGEND_SHAPES,1\n")
        f.write("LEGEND_COLORS,#2b8cbe\n")
        f.write("LEGEND_LABELS," + arg_count_label + " per MAG\n")

        f.write("DATA\n")

        for bin_id in bins:
            writer.writerow([bin_id, len(bin_to_args[bin_id])])

    print("Done. Upload these files to iTOL:")
    print(labels_output)
    print(genus_strip_output)
    print(arg_strip_output)
    print(arg_bar_output)
    print(arg_names_output)

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--color-map", default=None, help="genus_species_color_map_fig1_fig3_fig7.csv")
    parser.add_argument("--exclude-arg-type", action="append", default=[], help="ARG_type value to exclude; can be given more than once")
    parser.add_argument("--label-dictionary", default=None, help="TSV/CSV with ARG and ARG_display columns")
    args = parser.parse_args()
    import os
    os.makedirs(args.output_dir, exist_ok=True)
    generate_itol_annotations(
        args.input,
        labels_output=os.path.join(args.output_dir, "itol_labels.txt"),
        arg_bar_output=os.path.join(args.output_dir, "itol_arg_bar.txt"),
        arg_strip_output=os.path.join(args.output_dir, "itol_arg_count_colorstrip.txt"),
        genus_strip_output=os.path.join(args.output_dir, "itol_genus_colorstrip.txt"),
        shared_color_map=args.color_map,
        arg_names_output=os.path.join(args.output_dir, "itol_arg_names.txt"),
        exclude_arg_types=args.exclude_arg_type,
        arg_label_dictionary=args.label_dictionary
    )
