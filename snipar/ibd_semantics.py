"""Distinguish the two meanings of sibling sharing in a posterior archive."""

TRANSMISSIONS = "shared_parental_homologs"
ANCESTRAL = "ancestral_copy_matches"
PARENTAL = "parental_homolog_dosage"


def require_quantity(dataset, quantity):
    """Read unlabelled version-1 files but reject a declared, incompatible quantity."""
    label = dataset.attrs.get("quantity")
    if isinstance(label, bytes):
        label = label.decode()
    if label is not None and label != quantity:
        raise ValueError(f"Expected {quantity} in {dataset.name}, found {label}")
