"""
Extra TSEBRA candidate gene sets and the provenance of the final transcripts.

Candidate sets come from predict_unmasked = 1 (AUGUSTUS on the unmasked
genome, rules/augustus_predict/predict_unmasked.smk) and from
[paths] extra_candidate_gtf = name:path[,name:path...], gene models from any
other predictor (GTF or GFF3). Each extra set is converted to an AUGUSTUS-style
GTF with IDs prefixed '<name>_' (so they cannot collide with AUGUSTUS or
GeneMark IDs) and given to TSEBRA as a --gtf candidate set, filtered against
the hints like AUGUSTUS and GeneMark (run_tsebra.smk, candidate_gtfs).

clean_candidate_sets (extra_candidate_gtf only) removes redundant transcripts
that only an extra set contributed to TSEBRA's result: same intron chain as a
kept transcript, or a single exon inside a kept spliced one. Downstream rules
read braker.tsebra.cleaned.gtf instead of TSEBRA's raw output
(run_tsebra.smk, tsebra_result_gtf).

provenance/provenance.tsv labels each transcript of the final braker.gtf by
the gene sets with the identical coding structure (CDS plus stop codon):
'masked' if a set predicted on the soft-masked genome has it (masked AUGUSTUS,
GeneMark, training genes), otherwise the extra set(s) that have it (e.g.
'unmasked_augustus', 'vipsania'), or 'unmatched'. collect_results copies it to
results/provenance/.
"""


if config['extra_candidates']:

    rule prepare_candidate_set:
        """
        Convert an extra candidate gene set (GTF or GFF3) to an AUGUSTUS-style
        GTF for TSEBRA: gene/transcript lines, CDS, introns, start/stop codons,
        IDs prefixed '<name>_'.
        """
        input:
            lambda w: config['extra_candidates'][w.cand]
        output:
            gtf = "output/{sample}/candidates/{cand}.gtf"
        wildcard_constraints:
            cand = "|".join(config['extra_candidates'])
        threads: 1
        resources:
            mem_mb=mem_single_thread,
            runtime=int(config['slurm_args']['max_runtime'])
        container:
            BRAKER3_CONTAINER
        shell:
            r"""
            export PATH=/opt/conda/bin:$PATH
            export PYTHONNOUSERSITE=1
            set -euo pipefail
            python3 {script_dir}/unmasked_provenance.py candidate \
                --in {input} --prefix {wildcards.cand}_ --source {wildcards.cand} --out {output.gtf}
            """


    def _cleanup_sets(wildcards):
        """Evidence-based gene sets and extra candidate sets for the cleanup.
        AUGUSTUS on the unmasked genome counts as evidence-based here: a
        structure it also predicted is not removed as candidate-only."""
        sample = wildcards.sample
        t = get_tsebra_inputs(wildcards)
        sets = {
            "tsebra": f"output/{sample}/braker.tsebra.raw.gtf",
            "masked_augustus": f"output/{sample}/augustus.hints.fixed.gtf",
            "genemark": t["genemark_gtf"],
            "training": t["training_gtf"],
            "mode_decisions": mode_decision_files(wildcards),
        }
        for label, gtf in candidate_gtfs(sample):
            sets["unmasked_augustus" if label == "unmasked" else f"cand_{label}"] = gtf
        return sets

    def _cleanup_args(wildcards, input):
        args = []
        for k in input.keys():
            if k in ("tsebra", "mode_decisions"):
                continue
            if k.startswith("cand_"):
                args.append(f"--candidate {k[5:]}={input[k]}")
            else:
                args.append(f"--evidence {k}={input[k]}")
        return " ".join(args)

    rule clean_candidate_sets:
        """
        Remove redundant transcripts that only an extra candidate set
        contributed to TSEBRA's result (scripts/unmasked_provenance.py cleanup):
        a candidate-only transcript is removed when a kept transcript sharing
        its coding sequence has the same intron chain (it differs only at the
        coding ends) or when it is single-exon and the kept transcript is
        spliced. Runs after TSEBRA, so changing it does not rerun TSEBRA. The
        report lists every candidate-only transcript and its decision.
        """
        input:
            unpack(_cleanup_sets)
        output:
            gtf = "output/{sample}/braker.tsebra.cleaned.gtf",
            report = "output/{sample}/candidates/cleanup_report.tsv",
            summary = "output/{sample}/candidates/cleanup_summary.txt"
        params:
            sets = _cleanup_args
        threads: 1
        resources:
            mem_mb=mem_single_thread,
            runtime=int(config['slurm_args']['max_runtime'])
        container:
            BRAKER3_CONTAINER
        shell:
            r"""
            export PATH=/opt/conda/bin:$PATH
            export PYTHONNOUSERSITE=1
            set -euo pipefail
            python3 {script_dir}/unmasked_provenance.py cleanup \
                --gtf {input.tsebra} {params.sets} \
                --out {output.gtf} --report {output.report} --summary {output.summary}
            """


def _provenance_sources(wildcards):
    """Gene sets the final transcripts are matched against. GeneMark and the
    training genes come from the same mode-aware inputs as TSEBRA's."""
    sample = wildcards.sample
    t = get_tsebra_inputs(wildcards)
    sources = {
        "final": f"output/{sample}/braker.gtf",
        "masked_augustus": f"output/{sample}/augustus.hints.fixed.gtf",
        "genemark": t["genemark_gtf"],
        "training": t["training_gtf"],
    }
    for label, gtf in candidate_gtfs(sample):
        sources["unmasked_augustus" if label == "unmasked" else label] = gtf
    # decisions of the automatic mode fallback, as for run_tsebra
    sources["mode_decisions"] = mode_decision_files(wildcards)
    return sources


def _provenance_source_args(wildcards, input):
    return " ".join(f"--source {k}={input[k]}" for k in input.keys()
                    if k not in ("final", "mode_decisions"))


rule candidate_provenance:
    """
    Label each transcript of the final gene set by the gene sets with the
    identical coding structure.
    """
    input:
        unpack(_provenance_sources)
    output:
        tsv = "output/{sample}/provenance/provenance.tsv",
        summary = "output/{sample}/provenance/provenance_summary.txt"
    params:
        sources = _provenance_source_args
    threads: 1
    resources:
        mem_mb=mem_single_thread,
        runtime=int(config['slurm_args']['max_runtime'])
    container:
        BRAKER3_CONTAINER
    shell:
        r"""
        export PATH=/opt/conda/bin:$PATH
        export PYTHONNOUSERSITE=1
        set -euo pipefail
        python3 {script_dir}/unmasked_provenance.py provenance \
            --final {input.final} {params.sources} \
            --masked masked_augustus,genemark,training \
            --out {output.tsv} --summary {output.summary}
        """
