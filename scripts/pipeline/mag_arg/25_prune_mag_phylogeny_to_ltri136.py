#!/usr/bin/env python3
"""Prune an existing Newick tree to the LRTI136 HQ MAG catalogue."""

import argparse
import re
from dataclasses import dataclass, field
from pathlib import Path


@dataclass
class Node:
    name: str = ""
    length: str = ""
    children: list = field(default_factory=list)


def parse_newick(text):
    text = text.strip().rstrip(";")
    pos = 0

    def parse_label():
        nonlocal pos
        start = pos
        while pos < len(text) and text[pos] not in ",();":
            pos += 1
        token = text[start:pos].strip()
        if ":" in token:
            name, length = token.split(":", 1)
            return name, length
        return token, ""

    def parse_node():
        nonlocal pos
        if text[pos] == "(":
            pos += 1
            children = [parse_node()]
            while text[pos] == ",":
                pos += 1
                children.append(parse_node())
            if text[pos] != ")":
                raise ValueError(f"Expected ')' at position {pos}")
            pos += 1
            name, length = parse_label()
            return Node(name=name, length=length, children=children)
        name, length = parse_label()
        if not name:
            raise ValueError(f"Missing leaf label at position {pos}")
        return Node(name=name, length=length)

    root = parse_node()
    if pos != len(text):
        raise ValueError(f"Unexpected Newick text at position {pos}")
    return root


def prune(node, keep):
    if not node.children:
        return node if node.name in keep else None
    children = [x for child in node.children if (x := prune(child, keep)) is not None]
    if not children:
        return None
    node.children = children
    if len(children) == 1:
        child = children[0]
        if node.length:
            child.length = str(float(child.length or 0) + float(node.length))
        return child
    return node


def to_newick(node):
    label = node.name
    length = f":{node.length}" if node.length else ""
    if not node.children:
        return f"{label}{length}"
    return f"({','.join(to_newick(child) for child in node.children)}){label}{length}"


def leaves(node):
    if not node.children:
        return {node.name}
    return set().union(*(leaves(child) for child in node.children))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--tree", required=True, type=Path)
    parser.add_argument("--bins-dir", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--audit", required=True, type=Path)
    args = parser.parse_args()

    keep = {path.stem for path in args.bins_dir.glob("*.fa")}
    if not keep:
        raise ValueError(f"No MAG FASTA files found in {args.bins_dir}")
    root = parse_newick(args.tree.read_text())
    original = leaves(root)
    missing = keep - original
    if missing:
        raise ValueError("Retained MAGs absent from source tree: " + ", ".join(sorted(missing)))
    pruned = prune(root, keep)
    if pruned is None:
        raise ValueError("No retained MAGs remain after pruning")
    final = leaves(pruned)
    if final != keep:
        raise ValueError("Pruned tree tips do not match retained MAG catalogue")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(to_newick(pruned) + ";\n")
    args.audit.parent.mkdir(parents=True, exist_ok=True)
    removed = sorted(original - keep)
    with args.audit.open("w", encoding="utf-8") as handle:
        handle.write("metric\tvalue\n")
        handle.write(f"source_tree_tips\t{len(original)}\n")
        handle.write(f"retained_ltri136_tips\t{len(final)}\n")
        handle.write(f"pruned_tips\t{len(removed)}\n")
        handle.write("pruned_mag_ids\t" + ";".join(removed) + "\n")
    print(f"Pruned {len(removed)} tips; wrote {len(final)}-tip tree to {args.output}")


if __name__ == "__main__":
    main()
