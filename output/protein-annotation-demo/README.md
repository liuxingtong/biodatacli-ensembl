# Protein annotation demo

SciDataIndex was used for dataset discovery only. Protein instances were fetched separately from the official UniProt REST API using `(reviewed:true) AND (ft_binding:zinc)`, size=3.

Outputs contain 3 reviewed proteins, 22 zinc-binding feature records, 22 region-to-text instructions and 3 positive-only localization examples. All feature positions were checked against sequence length. Text is a deterministic template grounded in the binding-site record, not an LLM prediction.

Reviewed entries are not equivalent to experimentally proven individual features: inspect each evidence array and the experimental-evidence flag. Unannotated positions remain UNKNOWN; these examples are not complete residue masks and must not be blindly used as all-other-residues-negative BCE/Dice training data. Multiple annotated zinc sites are not necessarily one physical pocket. This small related-protein sample is for pipeline demonstration, not a benchmark or a train/test split.

No structural coordinates were downloaded. Match sequence versions and map residue numbering before adding PDB or AlphaFold structures. Raw responses are retained. No API key is stored in these deliverables.
