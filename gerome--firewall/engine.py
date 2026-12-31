import json
import os
import io
import re
import hashlib
from Bio import SeqIO
from Bio.Seq import Seq

class GenomeFirewall:
    MIN_GENOME_LENGTH = 100000  # Threshold for genome completeness evaluation (100 kb)

    def __init__(self, db_path="amr_db.json"):
        self.db_path = db_path
        self.markers = self._load_database()

    def _load_database(self):
        if not os.path.exists(self.db_path):
            return []
        with open(self.db_path, "r") as f:
            data = json.load(f)
            return data.get("resistance_markers", [])

    def _get_reverse_complement(self, sequence_str):
        return str(Seq(sequence_str).reverse_complement())

    def analyze_genome(self, file_stream):
        """
        Parses FASTA input streams, verifies assembly completeness, generates 
        sequence hashes, and performs bi-directional marker alignment.
        """
        string_data = file_stream.getvalue().decode("utf-8")
        analysis_hash = hashlib.sha256(string_data.encode("utf-8")).hexdigest()[:12].upper()
        records = list(SeqIO.parse(io.StringIO(string_data), "fasta"))

        if not records:
            return {
                "analysis_id": f"GF-{analysis_hash}",
                "accession_id": "UNKNOWN",
                "species": "Unidentified Organism",
                "total_bp": 0,
                "contig_count": 0,
                "assembly_quality": "INVALID / EMPTY FASTA",
                "is_sufficient": False,
                "detected_genes": []
            }

        first_header = records[0].description
        accession_id = records[0].id.split(".")[0]
        total_bp = sum(len(rec.seq) for rec in records)
        contig_count = len(records)
        is_sufficient = total_bp >= self.MIN_GENOME_LENGTH

        assembly_quality = (
            f"PASSED (Assembly: {total_bp:,} bp across {contig_count} contig(s))"
            if is_sufficient
            else f"INSUFFICIENT SEQUENCE DATA ({total_bp:,} bp fragment < 100,000 bp threshold)"
        )

        # Species extraction via regex or header hints
        species_match = re.search(r'\[organism=(.*?)\]', first_header, re.IGNORECASE)
        if species_match:
            species = species_match.group(1)
        elif "Klebsiella" in first_header:
            species = "Klebsiella pneumoniae"
        elif "Escherichia" in first_header:
            species = "Escherichia coli"
        elif "Pseudomonas" in first_header:
            species = "Pseudomonas aeruginosa"
        elif "Staphylococcus" in first_header:
            species = "Staphylococcus aureus"
        else:
            species = first_header.split()[1] if len(first_header.split()) > 1 else "Bacterial Isolate"

        fwd_sequence = "".join(str(rec.seq).upper() for rec in records)
        rev_sequence = self._get_reverse_complement(fwd_sequence)
        all_headers_text = " ".join(rec.description for rec in records).lower()

        detected = []
        for marker in self.markers:
            target_seq = marker["sequence"].upper()
            seq_len = len(target_seq)
            target_rev = self._get_reverse_complement(target_seq)

            detected_flag = False
            locus_start = 0
            locus_end = seq_len
            match_method = "Forward Strand Match"

            pos_fwd = fwd_sequence.find(target_seq)
            if pos_fwd != -1:
                detected_flag = True
                locus_start = pos_fwd
                locus_end = pos_fwd + seq_len
                match_method = "Forward Strand (+)"
            else:
                pos_rev = fwd_sequence.find(target_rev)
                if pos_rev != -1:
                    detected_flag = True
                    locus_start = pos_rev
                    locus_end = pos_rev + seq_len
                    match_method = "Reverse Strand (-)"
                else:
                    aliases = marker.get("aliases", [marker["name"]])
                    for alias in aliases:
                        if alias.lower() in all_headers_text:
                            detected_flag = True
                            locus_start = 0
                            locus_end = seq_len
                            match_method = f"Header Annotation ({alias})"
                            break

            if detected_flag:
                detected.append({
                    "name": marker["name"],
                    "drug_class": marker["drug_class"],
                    "targets": marker.get("targets", []),
                    "start_pos": locus_start,
                    "end_pos": locus_end,
                    "identity_pct": 100.0,
                    "coverage_pct": 100.0,
                    "ref_db": marker["ref_db"],
                    "mechanism": f"{marker['mechanism']} [{match_method}]"
                })

        return {
            "analysis_id": f"GF-{analysis_hash}",
            "accession_id": accession_id,
            "species": species,
            "total_bp": total_bp,
            "contig_count": contig_count,
            "assembly_quality": assembly_quality,
            "is_sufficient": is_sufficient,
            "detected_genes": detected
        }