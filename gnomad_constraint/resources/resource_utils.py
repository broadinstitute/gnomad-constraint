"""Resource utility functions and resource definitions for the constraint pipeline."""

import logging
from typing import Dict, Optional, Tuple, Union

import gnomad.resources.grch38.gnomad as gnomad_grch38
import gnomad.resources.grch38.reference_data as ref_grch38
import hail as hl
from gnomad.resources.grch38.gnomad import all_sites_an
from gnomad.resources.resource_utils import (
    BaseResource,
    ExpressionResource,
    TableResource,
    VersionedTableResource,
    import_gencode,
)
from gnomad.utils.reference_genome import get_reference_genome
from gnomad_qc.resource_utils import (
    PipelineResourceCollection,
    PipelineStepResourceCollection,
)

from gnomad_constraint.resources.constants import (
    CURRENT_VERSION,
    DATA_TYPES,
    EXTENSIONS,
    GENCODE_VERSION_MAP,
    MODEL_TYPES,
    RR_GENE_FLAGS_VERSION,
    RR_GNOCCHI_POST_FIX,
    SITES_VERSION_MAP,
    VEP_ANNOTATION,
    VEP_VERSION_MAP,
    VERSIONS,
)
from gnomad_constraint.utils.constraint import get_cds_transcripts_per_locus

logging.basicConfig(
    format="%(asctime)s (%(name)s %(lineno)s): %(message)s",
    datefmt="%m/%d/%Y %I:%M:%S %p",
)
logger = logging.getLogger("constraint_pipeline")
logger.setLevel(logging.INFO)


def check_param_scope(
    version: Optional[str] = None,
    model_type: Optional[str] = None,
    extension: Optional[str] = None,
    data_type: Optional[str] = None,
) -> None:
    """
    Check if the specified version, genomic region, and other parameters are in the scope of the constraint pipeline.

    :param version: One of the release versions (`VERSIONS`). Default is None.
    :param model_type: One of "plateau", "coverage". Default is None.
    :param extension: File extension. Default is None.
    :param data_type: One of "exomes", "genomes". Default is None.
    :return: None.
    """
    if data_type and data_type not in DATA_TYPES:
        raise ValueError(f"data_type must be one of: {DATA_TYPES}!")
    if model_type and model_type not in MODEL_TYPES:
        raise ValueError(f"model_type must be one of: {MODEL_TYPES}!")
    if extension and extension not in EXTENSIONS:
        raise ValueError(f"extension must be one of: {EXTENSIONS}!")
    if version and version not in VERSIONS:
        raise ValueError("The requested version doesn't exist!")


def get_vep_context_ht(version: str) -> TableResource:
    """
    Return VEP context Table corresponding to specified gnomAD version.

    gnomAD v4 versions use build GRCh38 and VEP version 105.

    :param version: Version of gnomAD.
    :return: VEP context Table Resource.
    """
    check_param_scope(version=version)

    return ref_grch38.vep_context.versions[VEP_VERSION_MAP[version]]


def get_sites_resource(data_type: str, version: str = CURRENT_VERSION) -> BaseResource:
    """
    Return genomes or exomes sites Table.

    :param data_type: One of "exomes" or "genomes".
    :param version: The version of the Table. Default is CURRENT_VERSION.
    :return: Genome or exomes sites Table.
    """
    check_param_scope(version=version, data_type=data_type)
    # Continue to use v3.1.2 for genomes as downsamplings are dropped in v4
    # versions.
    if data_type == "genomes":
        return gnomad_grch38.public_release(data_type).versions["3.1.2"]

    return gnomad_grch38.public_release(data_type).versions[SITES_VERSION_MAP[version]]


def get_gerp_ht(build: str) -> hl.Table:
    """
    Retrieve publicly released GERP scores.

    :param build: Build of the reference genomes to use. One of "GRCh37" or "GRCh38".
    :return: Table of GERP scores stored in 'S' annotation for the specified build.
    """
    return hl.experimental.load_dataset(
        name="gerp_scores", version="hg19", reference_genome=build
    )


def get_coverage_ht(
    data_type: str,
    version: str = CURRENT_VERSION,
) -> VersionedTableResource:
    """
    Return TableResource of coverage Table.

    :param data_type: One of "exomes", "genomes".
    :param version: One of the release versions (`VERSIONS`). Default is
        `CURRENT_VERSION`.
    :return: TableResource of coverage Table.
    """
    check_param_scope(version=version, data_type=data_type)

    return gnomad_grch38.coverage(data_type)


def get_gencode_checkpoint_root(
    version: str = CURRENT_VERSION,
    test: bool = False,
    directory_post_fix: Optional[str] = None,
) -> str:
    """
    Return the folder that holds a run's GENCODE checkpoints.

    The checkpoints feed the gene quality metrics and the constraint metrics, so
    they are kept under the run's own root: the testing root with ``test`` and the
    production root otherwise, each with the directory post-fix. A test run then
    never writes a checkpoint that a production run reads, and a production run
    never reads one from the scratch bucket.

    :param version: One of the release versions (`VERSIONS`). Default is
        `CURRENT_VERSION`.
    :param test: Whether the run is a test run. Default is False.
    :param directory_post_fix: Post-fix of the run's directory. Default is None.
    :return: Path of the folder that holds the run's GENCODE checkpoints.
    """
    return get_constraint_root(
        version=version, test=test, post_fix=directory_post_fix, sub_dir="gencode"
    )


def get_gencode_ht(
    version: str,
    overwrite: bool = False,
    test: bool = False,
    directory_post_fix: Optional[str] = None,
) -> hl.Table:
    """
    Retrieve GENCODE Table with transcript version annotations.

    Re-imports the GENCODE GTF with ``include_version=True`` so that both
    ``transcript_id_version`` and ``gene_id_version`` fields are present,
    then checkpoints the result so subsequent calls read from the checkpoint. The
    checkpoint is kept under the run's own root
    (:func:`get_gencode_checkpoint_root`).

    :param version: gnomAD version. The GENCODE version that the context Table's
        VEP version annotates with (v39 for VEP 105) is re-imported with version
        fields and checkpointed.
    :param overwrite: Whether to rebuild the checkpoint even if it exists. Default is
        False.
    :param test: Whether the run is a test run, whose checkpoint is kept under the
        testing root. Default is False.
    :param directory_post_fix: Post-fix of the run's directory. Default is None.
    :return: Table of GENCODE data with version annotations.
    """
    check_param_scope(version=version)
    gencode_version = GENCODE_VERSION_MAP[VEP_VERSION_MAP[version]]
    import_args = ref_grch38.gencode.versions[gencode_version].import_args
    ht = import_gencode(**import_args, include_version=True)
    root = get_gencode_checkpoint_root(version, test, directory_post_fix)
    checkpoint_path = f"{root}/gencode_{gencode_version}_with_versions.ht"

    return ht.checkpoint(
        checkpoint_path, overwrite=overwrite, _read_if_exists=not overwrite
    )


def get_gencode_cds_ht(
    version: str = CURRENT_VERSION,
    overwrite: bool = False,
    test: bool = False,
    directory_post_fix: Optional[str] = None,
) -> TableResource:
    """Build and checkpoint a per-locus GENCODE CDS transcript ID table.

    Calls :func:`get_gencode_ht` to retrieve the GENCODE table and
    :func:`~gnomad_constraint.utils.constraint.get_cds_transcripts_per_locus` to get
    the transcript IDs whose CDS covers each locus (dropping chrY PAR copies, which
    share the chrX copy's transcript ID). The result is checkpointed under the run's
    own root (:func:`get_gencode_checkpoint_root`; read if it already exists, unless
    ``overwrite`` is set) and returned as a :class:`TableResource`.

    :param version: One of the release versions (`VERSIONS`). Default is
        `CURRENT_VERSION`.
    :param overwrite: Whether to rebuild the checkpoint, and the GENCODE checkpoint it
        is built from, even if they exist. Default is False.
    :param test: Whether the run is a test run, whose checkpoints are kept under the
        testing root. Default is False.
    :param directory_post_fix: Post-fix of the run's directory. Default is None.
    :return: TableResource of GENCODE CDS positions, keyed by locus with
        ``transcript_id`` (array of transcript IDs whose CDS covers that
        position).
    """
    check_param_scope(version=version)
    root = get_gencode_checkpoint_root(version, test, directory_post_fix)
    path = f"{root}/gencode_cds_positions.no_y_par.ht"

    gencode_ht = get_cds_transcripts_per_locus(
        get_gencode_ht(version, overwrite, test, directory_post_fix)
    )
    gencode_ht.checkpoint(path, overwrite=overwrite, _read_if_exists=not overwrite)

    return TableResource(path)


def get_constraint_root(
    version: str = CURRENT_VERSION,
    test: bool = False,
    post_fix: Optional[str] = None,
    sub_dir: Optional[str] = None,
) -> str:
    """
    Return path to constraint root folder.

    :param version: Version of constraint path to return. Default is CURRENT_VERSION.
    :param test: Whether to use a tmp path. Default is False.
    :param post_fix: Postfix to append to the path. Default is None.
    :param sub_dir: Subdirectory to append to the path. Default is None.
    :return: Root path to constraint resources folder.
    """
    post_fix = post_fix or ""
    if post_fix:
        post_fix = f"_{post_fix}"

    sub_dir = sub_dir or ""
    if sub_dir:
        sub_dir = f"/{sub_dir}"

    constraint_dir = f"constraint{post_fix}{sub_dir}"

    if test:
        return f"gs://gnomad-tmp/gnomad_v{version}_testing/{constraint_dir}"

    return f"gs://gnomad/v{version}/{constraint_dir}"


def get_constraint_data(
    name: str,
    version: str = CURRENT_VERSION,
    test: bool = False,
    directory_post_fix: Optional[str] = None,
    sub_dir: Optional[str] = None,
    extension: str = "ht",
    path_post_fix: Optional[str] = None,
) -> Union[TableResource, str, ExpressionResource]:
    """
    Return path, TableResource, or ExpressionResource of requested constraint data.

    :param name: Name of the constraint data to retrieve.
    :param version: One of the release versions (`VERSIONS`). Default is
        `CURRENT_VERSION`.
    :param test: Whether the Table is for testing purpose and only contains a subset of
        the data. Default is False.
    :param directory_post_fix: Postfix to append to the root path. Default is None.
    :param sub_dir: Subdirectory to append to the path. Default is None.
    :param extension: File extension. Default is "ht".
    :param path_post_fix: Postfix to append to the file name. Default is None.
    :return: Path, TableResource, or ExpressionResource of the constraint data.
    """
    check_param_scope(version, extension=extension)

    path_post_fix = path_post_fix or ""
    if path_post_fix:
        path_post_fix = f".{path_post_fix}"

    root_dir = get_constraint_root(
        version=version,
        test=test,
        post_fix=directory_post_fix,
        sub_dir=sub_dir,
    )
    path = f"{root_dir}/gnomad.v{version}.{name}{path_post_fix}.{extension}"

    if extension == "ht":
        return TableResource(path)
    if extension in {"tsv", "tsv.bgz", "log"}:
        return path
    if extension == "he":
        return ExpressionResource(path)


def get_mutation_ht(**kwargs) -> TableResource:
    """
    Return mutation Table that includes the baseline mutation rate for each substitution and context.

    :return: Mutation rate Table.
    """
    return get_constraint_data("mutation_rate", sub_dir="mutation_rate", **kwargs)


def get_release_mutation_ht(**kwargs) -> TableResource:
    """
    Return TableResource for the release mutation rate Table.

    :return: TableResource of the release mutation rate Table.
    """
    return get_constraint_data("mutation_rate", sub_dir="release", **kwargs)


def get_release_mutation_tsv_path(**kwargs) -> str:
    """
    Return path for the release mutation rate TSV.

    :return: Path of the release mutation rate TSV.
    """
    return get_constraint_data(
        "mutation_rate", sub_dir="release", extension="tsv", **kwargs
    )


def get_release_constraint_ht(**kwargs) -> TableResource:
    """
    Return TableResource for the release constraint metrics Table.

    :return: TableResource of the release constraint metrics Table.
    """
    return get_constraint_data("constraint_metrics", sub_dir="release", **kwargs)


def get_release_constraint_tsv_path(**kwargs) -> str:
    """
    Return path for the release constraint metrics TSV.

    :return: Path of the release constraint metrics TSV.
    """
    return get_constraint_data(
        "constraint_metrics", sub_dir="release", extension="tsv.bgz", **kwargs
    )


def get_annotated_context_ht(**kwargs) -> TableResource:
    """
    Return TableResource of annotated context Table.

    :return: TableResource of annotated context Table.
    """
    return get_constraint_data(
        "annotated_context", sub_dir="preprocessed_data", **kwargs
    )


def get_preprocessed_ht(**kwargs) -> TableResource:
    """
    Return TableResource of preprocessed genome, exomes, and context Table.

    :return: TableResource of processed context Table.
    """
    return get_constraint_data(
        "context.preprocessed", sub_dir="preprocessed_data", **kwargs
    )


def get_training_dataset(**kwargs) -> TableResource:
    """
    Return TableResource of training dataset with observed and possible variant count.

    :return: TableResource of training dataset.
    """
    return get_constraint_data("constraint_training", sub_dir="training_data", **kwargs)


def get_training_tsv_path(**kwargs) -> str:
    """
    Return tsv of training dataset with observed and possible variant count.

    :return: TSV path of training dataset.
    """
    return get_constraint_data(
        "constraint_training", sub_dir="training_data", extension="tsv.bgz", **kwargs
    )


def get_models(model_type: str, **kwargs) -> ExpressionResource:
    """
    Return path to a HailExpression that contains desired model type.

    :param model_type: The type of model. One of "plateau", "coverage". Default is None.
    :return: Path to the specified model.
    """
    check_param_scope(model_type=model_type)
    return get_constraint_data(model_type, sub_dir="models", extension="he", **kwargs)


def get_per_variant_expected_dataset(**kwargs) -> TableResource:
    """
    Return TableResource containing the expected variant counts and observed:expected ratio.

    :return: Path of the model.
    """
    return get_constraint_data(
        "per_variant_expected",
        sub_dir=f"apply_models/{VEP_ANNOTATION}",
        **kwargs,
    )


def get_aggregated_per_variant_expected(**kwargs) -> TableResource:
    """
    Return TableResource containing the expected variant counts and observed:expected ratio.

    :return: Path of the model.
    """
    return get_constraint_data(
        "per_variant_expected.aggregated",
        sub_dir=f"apply_models/{VEP_ANNOTATION}",
        **kwargs,
    )


def get_aggregated_expected(**kwargs) -> TableResource:
    """
    Return TableResource for the aggregated expected variant counts Table.

    This is the output of the aggregated model application path, where counts
    are aggregated before applying models (as opposed to the per-variant path).

    :return: TableResource of the aggregated expected Table.
    """
    return get_constraint_data(
        "aggregated_expected",
        sub_dir=f"apply_models/{VEP_ANNOTATION}",
        **kwargs,
    )


def get_constraint_group_ht(**kwargs) -> TableResource:
    """
    Return TableResource of constraint group Table.

    :return: TableResource of constraint group Table.
    """
    return get_constraint_data(
        "constraint_group",
        sub_dir=f"apply_models/{VEP_ANNOTATION}",
        **kwargs,
    )


def get_constraint_metrics_dataset(**kwargs) -> TableResource:
    """
    Return TableResource of pLI scores, observed:expected ratio, 90% confidence interval around the observed:expected ratio, and z scores.

    :return: TableResource of constraint metrics.
    """
    return get_constraint_data(
        "constraint_metrics",
        sub_dir=f"metrics/{VEP_ANNOTATION}",
        **kwargs,
    )


def get_pre_rank_constraint_metrics_dataset(**kwargs) -> TableResource:
    """
    Return TableResource of constraint metrics before rank and bin annotations are added.

    This is the output of :func:`compute_constraint_metrics` and the input to
    :func:`compute_constraint_percentile_bins`. Keeping it as its own dataset
    allows the ranking to be recomputed without rerunning the metrics.

    :return: TableResource of constraint metrics without rank annotations.
    """
    return get_constraint_data(
        "constraint_metrics_pre_rank",
        sub_dir=f"metrics/{VEP_ANNOTATION}",
        **kwargs,
    )


def get_gene_quality_metrics_ht(**kwargs) -> TableResource:
    """
    Return TableResource of per-transcript gene quality metrics.

    Contains coverage and mapping quality metrics per transcript used for
    annotating the release constraint Table.

    :return: TableResource of gene quality metrics.
    """
    return get_constraint_data("gene_quality_metrics", sub_dir="metrics", **kwargs)


def get_lof_threshold_tsv_path(**kwargs) -> str:
    """
    Return path for the LoF OE CI upper bin thresholds TSV.

    :return: Path of the LoF threshold TSV.
    """
    return get_constraint_data(
        "loeuf_percentile_thresholds", sub_dir="release", extension="tsv", **kwargs
    )


def get_release_downsampling_tsv_path(**kwargs) -> str:
    """
    Return path for the release per-genetic-ancestry downsampling TSV.

    :return: Path of the release downsampling TSV.
    """
    return get_constraint_data(
        "constraint_metrics.downsampling",
        sub_dir="release",
        extension="tsv.bgz",
        **kwargs,
    )


def get_logging_path(name: str, **kwargs) -> str:
    """
    Create a path for Hail log files.

    :param name: Name of log file.
    :return: Output log path.
    """
    return get_constraint_data(
        name, sub_dir="logging", extension="log", test=True, **kwargs
    )


def filter_for_test(
    ht: hl.Table,
    use_gene_list: bool = False,
) -> hl.Table:
    """
    Filter ``ht`` to chr20, chrX, and chrY, or to six genes, for testing.

    The genes are PCSK9 (chr1), ADNP and ANGPT4 (chr20), OFD1 and FAAH2 (chrX), and
    ZFY (chrY).

    :param ht: Table to filter.
    :param use_gene_list: Whether to filter to the six genes instead of all of chr20,
        chrX, and chrY.
    :return: Filtered Table for testing.
    """
    rg = get_reference_genome(ht.locus)
    if use_gene_list:
        keep_regions = [
            "chr1:55039447-55064852",  # PCSK9
            "chr20:50888916-50931437",  # ADNP
            "chr20:869900-916334",  # ANGPT4
            "chrX:13734743-13777955",  # OFD1
            "chrX:57286706-57489193",  # FAAH2
            "chrY:2935281-2982506",  # ZFY
        ]
        keep = [hl.parse_locus_interval(c, reference_genome=rg) for c in keep_regions]
    else:
        keep = [
            hl.parse_locus_interval(c, reference_genome=rg)
            for c in [rg.contigs[19], rg.x_contigs[0], rg.y_contigs[0]]
        ]
        logger.info("Filtering the context HT to chr20, chrX, and chrY for testing...")

    return hl.filter_intervals(ht, keep)


def get_adj_r_ht() -> TableResource:
    """
    Return TableResource of the adj_r per-context methylation genome 1kb autosome aggregate Table.

    :return: TableResource of the Table with the adj_r annotation.
    """
    return TableResource(
        "gs://gnomad/v4.1/constraint/resources/annotations/ht/"
        "adj_r_per_context_methyl_genome_1kb_autosome.agg.ht"
    )


def get_syn_adj_r_ht() -> TableResource:
    """
    Return TableResource of the synonymous DNM adj_r per-context methylation genome 1kb autosome Table.

    :return: TableResource of the Table with the adj_r dict annotation keyed by
        interval.
    """
    return TableResource(
        "gs://gnomad/v4.1/constraint/resources/annotations/ht/"
        "adj_r_syn_dnm_per_context_methyl_genome_1kb_autosome.agg.ht"
    )


def get_dnm_sources() -> Dict[str, Union[str, TableResource]]:
    """
    Return the sources of the de novo mutation (DNM) cohorts used to train the rr models.

    A cohort's source is the path of its published file, or, for a cohort released as
    a gnomAD Hail Table, its gnomad_methods resource. The cohorts, and the genome
    build of their positions:

        - ``satterstrom_2026_asd``, ``satterstrom_2026_ddd``: Satterstrom 2026 autism
          (ASD) and developmental disorder (DDD) DNMs, GRCh38.
        - ``decode_psychencode``: the deCODE and PsychENCODE DNMs Gnocchi used,
          GRCh38.
        - ``gnomad_v4_1``: gnomAD v4.1 high-quality coding de novos, GRCh38 (the
          ``de_novo`` public release resource).
        - ``ofc_2020``: orofacial cleft DNMs, with GRCh38 positions.
        - ``chd_2017``: congenital heart disease DNMs, GRCh37.
        - ``ee_2014``: epileptic encephalopathy DNMs, GRCh37.
        - ``cdh_2021``: congenital diaphragmatic hernia DNMs, GRCh37.

    Each cohort is read and keyed by its entry in
    :data:`gnomad_constraint.utils.import_data.DNM_COHORT_FORMATS`.

    :return: Dictionary of cohort name to its file path or resource.
    """
    grch38 = "gs://regional_missense_constraint/resources/GRCh38/reference_data"
    return {
        "satterstrom_2026_asd": f"{grch38}/Satterstrom_2026_ASD_dnv_SNV_indel.txt.gz",
        "satterstrom_2026_ddd": f"{grch38}/Satterstrom_2026_DDD_dnv_SNV_indel.txt.gz",
        "decode_psychencode": (
            "gs://gnomad-nc-constraint-v31-paper/misc/DNM_decode_psychencode.flip2hl.txt"
        ),
        "gnomad_v4_1": gnomad_grch38.de_novo().versions["4.1"],
        "ofc_2020": (
            "gs://regional_missense_constraint/resources/GRCh37/reference_data/"
            "OFC_2020_denovos.txt"
        ),
        "chd_2017": (
            "gs://regional_missense_constraint/resources/GRCh37/reference_data/"
            "CHD_2017_denovos.txt"
        ),
        "ee_2014": (
            "gs://regional_missense_constraint/resources/GRCh37/reference_data/"
            "EE_2014_denovos.txt"
        ),
        "cdh_2021": (
            "gs://regional_missense_constraint/resources/GRCh37/reference_data/"
            "CDH_2021_denovos.txt"
        ),
    }


def get_published_genomic_features_path() -> str:
    """
    Return the path to the published Gnocchi 1kb regional genomic feature matrix.

    The matrix covers chr1-22 and has an ``element_id`` column ("chr-start-end",
    BED coordinates) followed by ``GENOMIC_FEATURE_COLUMNS``.

    :return: Path to the published feature matrix.
    """
    return "gs://gnomad-nc-constraint-v31-paper/misc/genomic_features13_genome_1kb.txt"


def get_dnm_ht(**kwargs) -> TableResource:
    """
    Return TableResource of the de novo mutation (DNM) site Table.

    :return: TableResource of the DNM Table.
    """
    return get_constraint_data("dnm", sub_dir="imported_data", **kwargs)


def get_genomic_features_ht(**kwargs) -> TableResource:
    """
    Return TableResource of the 1kb regional genomic feature Table keyed by interval.

    :return: TableResource of the genomic feature Table.
    """
    return get_constraint_data(
        "genomic_features13_1kb", sub_dir="imported_data", **kwargs
    )


def get_rr_gene_flags_ht() -> TableResource:
    """
    Return the constraint metrics Table whose gene flags pick the genes left out of rr training.

    This is pinned to the ``RR_GENE_FLAGS_VERSION`` (v4.1.2) constraint metrics
    Table, whatever version rr is computed for.

    :return: Constraint metrics TableResource.
    """
    return get_constraint_metrics_dataset(version=RR_GENE_FLAGS_VERSION)


def get_rr_site_features_ht(**kwargs) -> TableResource:
    """
    Return TableResource of the rr site features (DNM and background sites).

    :return: TableResource of the rr site features Table.
    """
    return get_constraint_data("rr_site_features", sub_dir="regional_rate", **kwargs)


def get_rr_feature_screen_ht(**kwargs) -> TableResource:
    """
    Return TableResource of the univariate screen of the rr features in each context.

    :return: TableResource of the rr feature screen Table.
    """
    return get_constraint_data("rr_feature_screen", sub_dir="regional_rate", **kwargs)


def get_rr_training_ht(**kwargs) -> TableResource:
    """
    Return TableResource of the rr training Table the models are fit and tuned on.

    :return: TableResource of the rr training Table.
    """
    return get_constraint_data("rr_training", sub_dir="regional_rate", **kwargs)


def get_rr_penalty_tuning_ht(**kwargs) -> TableResource:
    """
    Return TableResource of the held-out log loss of the rr models per ridge penalty.

    :return: TableResource of the rr penalty tuning Table.
    """
    return get_constraint_data("rr_penalty_tuning", sub_dir="regional_rate", **kwargs)


def get_rr_models_ht(**kwargs) -> TableResource:
    """
    Return TableResource of the per-context rr model parameters.

    :return: TableResource of the rr model Table.
    """
    return get_constraint_data("rr_models", sub_dir="regional_rate", **kwargs)


def get_regional_rr_ht(**kwargs) -> TableResource:
    """
    Return TableResource of the per-window, per-context regional rr Table.

    The Table is keyed by ``interval`` (1kb windows) and has an ``adj_r`` dict
    mapping each strand-collapsed trinucleotide context to its rr.

    :return: TableResource of the rr Table.
    """
    return get_constraint_data("syn_dnm_rr_1kb", sub_dir="regional_rate", **kwargs)


def _join_post_fixes(*post_fixes: Optional[str]) -> Optional[str]:
    """
    Join path post-fixes with ".", leaving out missing ones.

    :param post_fixes: Post-fixes, each a string or None.
    :return: The joined post-fix, or None if there is none.
    """
    return ".".join(p for p in post_fixes if p) or None


def get_constraint_resources(
    version: str,
    overwrite: bool,
    test: bool,
    models: Tuple[str, ...] = ("plateau", "coverage"),
    directory_post_fix: Optional[str] = None,
    path_post_fix: Optional[str] = None,
    skip_pre_rank_metrics: bool = False,
    use_aggregated_expected: bool = False,
    apply_regional_rr: bool = False,
    rr_feature_screen: bool = False,
    gnocchi_rr: bool = False,
) -> PipelineResourceCollection:
    """
    Get PipelineResourceCollection for all resources needed in the constraint pipeline.

    :param version: Version of constraint resources to use.
    :param overwrite: Whether to overwrite existing resources.
    :param test: Whether to use test resources.
    :param models: Models to use. Default is ("plateau", "coverage").
    :param directory_post_fix: Post-fix to add to the directory path of the resources.
    :param path_post_fix: Post-fix to add to the path of the resources. It can't end
        in a tag this function adds itself (``rr``, ``rr_{RR_GNOCCHI_POST_FIX}``, or
        ``RR_GNOCCHI_POST_FIX``), which would give the run another run's paths, or
        start with ``aggregated`` or ``downsampling``, which would give one output
        the path that another run gives a different output.
    :param skip_pre_rank_metrics: Whether ``--compute-constraint-metrics`` reuses an
        existing pre-rank metrics Table, which then becomes its input instead of
        an output. Default is False.
    :param use_aggregated_expected: Whether ``--aggregate-by-constraint-groups``
        reads the ``--apply-models-aggregated`` output instead of the
        ``--aggregate-per-variant-expected`` output. Default is False.
    :param apply_regional_rr: Whether the constraint metrics steps use the regional
        rr. ``--aggregate-per-variant-expected`` then applies the rr Table, which
        becomes one of its inputs, as do the rr models it checks rr was computed
        from, and the outputs from that step through
        ``--compute-constraint-metrics`` get an ``rr`` path post-fix, so they don't
        replace the Tables without rr. The release Table and TSVs keep their
        standard names. Can't be combined with ``use_aggregated_expected``. Default
        is False.
    :param rr_feature_screen: Whether ``--create-rr-training-set`` selects the rr
        model features from the ``--screen-rr-features`` output, which then becomes one
        of its inputs. Default is False.
    :param gnocchi_rr: Whether this is a ``--gnocchi-rr`` run. ``RR_GNOCCHI_POST_FIX``
        is then added to the paths of the rr training set, penalty tuning, models,
        and rr Table (after the path post-fix), and with ``apply_regional_rr``, the
        outputs from ``--aggregate-per-variant-expected`` on, the release Table and
        TSVs included, get ``rr_{RR_GNOCCHI_POST_FIX}`` in place of ``rr``, so such a
        run never replaces the release. The steps that write those four rr Tables
        are named with ``--gnocchi-rr``, so a missing-input error names the command
        that writes the Gnocchi Table. The site features and feature screen don't
        take it. Default is False.
    :return: PipelineResourceCollection containing resources for all steps of the
        constraint pipeline.
    """
    if apply_regional_rr and use_aggregated_expected:
        raise ValueError(
            "--apply-regional-rr can't be combined with --use-aggregated-expected:"
            " the --apply-models-aggregated output has no rr."
        )

    # The tags below are added to the path post-fix of rr runs. A path post-fix that
    # already ends in one would give this run the paths of another kind of run: "rr"
    # without --apply-regional-rr names the Tables of an rr run with no post-fix.
    reserved_tags = ("rr", f"rr_{RR_GNOCCHI_POST_FIX}", RR_GNOCCHI_POST_FIX)
    if path_post_fix and path_post_fix.split(".")[-1] in reserved_tags:
        raise ValueError(
            f"--path-post-fix can't end in {', '.join(reserved_tags)}: the pipeline"
            " adds those tags itself to the paths of --apply-regional-rr and"
            " --gnocchi-rr runs, so this run would read and write another run's"
            " Tables. Use another post-fix."
        )

    # A path post-fix goes between an output's name and its extension, and two
    # outputs are named after another one plus a dotted part:
    # "per_variant_expected.aggregated" and "constraint_metrics.downsampling". A path
    # post-fix that starts with that part would give the first output of the pair
    # (the per-variant expected Table, the release TSV) the path that a run without
    # that part gives the second.
    reserved_names = ("aggregated", "downsampling")
    if path_post_fix and path_post_fix.split(".")[0] in reserved_names:
        raise ValueError(
            f"--path-post-fix can't start with {' or '.join(reserved_names)}: those"
            " are parts of output names (per_variant_expected.aggregated and"
            " constraint_metrics.downsampling), so an output of this run would get"
            " the path of a different output of another run. Use another post-fix."
        )

    # Initialize constraint pipeline resource collection.
    constraint_pipeline = PipelineResourceCollection(
        pipeline_name="constraint",
        overwrite=overwrite,
    )

    # Make dictionary for prepare_context input Tables.
    input_hts = {
        "context_ht": get_vep_context_ht(version),
        "methylation_ht": ref_grch38.methylation_sites,
        "adj_r_ht": get_adj_r_ht(),
        "syn_adj_r_ht": get_syn_adj_r_ht(),
    }
    for d in ["exomes", "genomes"]:
        input_hts[f"{d}_coverage_ht"] = get_coverage_ht(d, version)
        input_hts[f"{d}_sites_ht"] = get_sites_resource(d, version)
        input_hts[f"{d}_an_ht"] = all_sites_an(d)

    common_params = {
        "version": version,
        "test": test,
        "directory_post_fix": directory_post_fix,
    }

    rr_post_fix = RR_GNOCCHI_POST_FIX if gnocchi_rr else None
    gnocchi_flag = " --gnocchi-rr" if gnocchi_rr else ""

    # With rr, the outputs from --aggregate-per-variant-expected through
    # --compute-constraint-metrics get an "rr" path post-fix, so they sit beside the
    # Tables without rr instead of replacing them. The release Table and TSVs keep
    # their standard names, since they are what gets released, except in an rr run
    # with its own post-fix (--gnocchi-rr), whose outputs all get "rr_{rr_post_fix}".
    metrics_post_fix = path_post_fix
    if apply_regional_rr:
        rr_tag = f"rr_{rr_post_fix}" if rr_post_fix else "rr"
        metrics_post_fix = _join_post_fixes(path_post_fix, rr_tag)
    release_post_fix = metrics_post_fix if rr_post_fix else path_post_fix

    # The rr imports take neither post-fix.
    import_dnms = PipelineStepResourceCollection(
        "prepare_data.py --import-dnms",
        output_resources={"dnm_ht": get_dnm_ht(version=version, test=test)},
        input_resources={"published DNMs": get_dnm_sources()},
    )
    import_genomic_features = PipelineStepResourceCollection(
        "prepare_data.py --import-genomic-features",
        output_resources={
            "genomic_features_ht": get_genomic_features_ht(version=version, test=test)
        },
        input_resources={
            "published genomic features": {
                "published_features_path": get_published_genomic_features_path()
            }
        },
    )
    prepare_context = PipelineStepResourceCollection(
        "prepare_data.py --prepare-context-ht",
        output_resources={
            "annotated_context_ht": get_annotated_context_ht(**common_params)
        },
        input_resources={"gnomAD resources": input_hts},
    )
    preprocess_data = PipelineStepResourceCollection(
        "prepare_data.py --preprocess-data",
        output_resources={
            "temp_preprocess_data_ht": get_preprocessed_ht(**common_params),
        },
        pipeline_input_steps=[prepare_context],
    )
    compute_gene_quality_metrics_step = PipelineStepResourceCollection(
        "prepare_data.py --compute-gene-quality-metrics",
        output_resources={
            "gene_quality_metrics_ht": get_gene_quality_metrics_ht(**common_params)
        },
        add_input_resources={
            "gnomAD resources": {
                "exomes_sites_ht": input_hts["exomes_sites_ht"],
                "seg_dup_intervals": ref_grch38.seg_dup_intervals,
                "lcr_intervals": ref_grch38.lcr_intervals,
            },
        },
        pipeline_input_steps=[preprocess_data],
    )
    calculate_gerp_cutoffs = PipelineStepResourceCollection(
        "prepare_data.py --calculate-gerp-cutoffs",
        output_resources={},
        pipeline_input_steps=[prepare_context],
    )
    calculate_mutation_rate = PipelineStepResourceCollection(
        "expected_models.py --calculate-mutation-rate",
        output_resources={"mutation_ht": get_mutation_ht(**common_params)},
        pipeline_input_steps=[preprocess_data],
    )
    create_training_set = PipelineStepResourceCollection(
        "expected_models.py --create-training-set",
        output_resources={
            "train_ht": get_training_dataset(
                **common_params, path_post_fix=path_post_fix
            ),
            "train_tsv": get_training_tsv_path(
                **common_params, path_post_fix=path_post_fix
            ),
        },
        pipeline_input_steps=[preprocess_data, calculate_mutation_rate],
    )
    build_models = PipelineStepResourceCollection(
        "expected_models.py --build-models",
        output_resources={
            f"model_{m}": get_models(m, **common_params, path_post_fix=path_post_fix)
            for m in models
        },
        pipeline_input_steps=[create_training_set],
    )
    apply_models_per_variant = PipelineStepResourceCollection(
        "expected_counts.py --apply-models-per-variant",
        output_resources={
            "per_variant_apply_ht": get_per_variant_expected_dataset(
                **common_params, path_post_fix=path_post_fix
            )
        },
        pipeline_input_steps=[preprocess_data, calculate_mutation_rate, build_models],
    )
    # The rr model Tables take only the directory post-fix, like the preprocessed
    # Table and the imports they are built from, so a --path-post-fix run reuses the
    # models; a --gnocchi-rr run's also take its rr post-fix. The rr Table is
    # normalized on the per-variant expected Table of the same run, so it takes both
    # post-fixes, then the rr post-fix.
    rr_model_params = {**common_params, "path_post_fix": rr_post_fix}
    rr_params = {
        **common_params,
        "path_post_fix": _join_post_fixes(path_post_fix, rr_post_fix),
    }
    create_rr_site_features = PipelineStepResourceCollection(
        "expected_models.py --create-rr-site-features",
        output_resources={
            "rr_site_features_ht": get_rr_site_features_ht(**common_params)
        },
        pipeline_input_steps=[import_dnms, import_genomic_features, preprocess_data],
        add_input_resources={
            "constraint metrics with gene flags": {
                "gene_flags_ht": get_rr_gene_flags_ht()
            }
        },
    )
    screen_rr_features = PipelineStepResourceCollection(
        "expected_models.py --screen-rr-features",
        output_resources={
            "rr_feature_screen_ht": get_rr_feature_screen_ht(**common_params)
        },
        pipeline_input_steps=[create_rr_site_features],
    )
    create_rr_training_set = PipelineStepResourceCollection(
        f"expected_models.py --create-rr-training-set{gnocchi_flag}",
        output_resources={"rr_training_ht": get_rr_training_ht(**rr_model_params)},
        # The genomic features and DNMs are read only to check the site features are
        # of them.
        pipeline_input_steps=[
            import_dnms,
            import_genomic_features,
            create_rr_site_features,
        ]
        + ([screen_rr_features] if rr_feature_screen else []),
    )
    tune_rr_penalty = PipelineStepResourceCollection(
        f"expected_models.py --tune-rr-penalty{gnocchi_flag}",
        output_resources={
            "rr_penalty_tuning_ht": get_rr_penalty_tuning_ht(**rr_model_params)
        },
        # The site features are read only to check the training set is of them.
        pipeline_input_steps=[create_rr_site_features, create_rr_training_set],
    )
    train_rr_models = PipelineStepResourceCollection(
        f"expected_models.py --train-rr-models{gnocchi_flag}",
        output_resources={"rr_models_ht": get_rr_models_ht(**rr_model_params)},
        pipeline_input_steps=[
            create_rr_site_features,
            create_rr_training_set,
            tune_rr_penalty,
        ],
    )
    compute_rr = PipelineStepResourceCollection(
        f"expected_counts.py --compute-rr{gnocchi_flag}",
        output_resources={"regional_rr_ht": get_regional_rr_ht(**rr_params)},
        # The DNMs, site features, and training set are read only to check the
        # models are of them.
        pipeline_input_steps=[
            import_dnms,
            import_genomic_features,
            create_rr_site_features,
            create_rr_training_set,
            train_rr_models,
            apply_models_per_variant,
        ],
    )
    aggregate_per_variant_expected = PipelineStepResourceCollection(
        "constraint_metrics.py --aggregate-per-variant-expected",
        output_resources={
            "apply_ht": get_aggregated_per_variant_expected(
                **common_params, path_post_fix=metrics_post_fix
            )
        },
        pipeline_input_steps=[apply_models_per_variant],
        # The rr models are read only to check rr was computed from them.
        add_input_resources=(
            {
                f"expected_counts.py --compute-rr{gnocchi_flag}": {
                    "regional_rr_ht": get_regional_rr_ht(**rr_params)
                },
                f"expected_models.py --train-rr-models{gnocchi_flag}": {
                    "rr_models_ht": get_rr_models_ht(**rr_model_params)
                },
            }
            if apply_regional_rr
            else None
        ),
    )
    apply_models_aggregated = PipelineStepResourceCollection(
        "expected_counts.py --apply-models-aggregated",
        output_resources={
            "aggregated_expected_ht": get_aggregated_expected(
                **common_params, path_post_fix=path_post_fix
            )
        },
        pipeline_input_steps=[preprocess_data, calculate_mutation_rate, build_models],
    )
    if use_aggregated_expected:
        aggregate_by_constraint_groups = PipelineStepResourceCollection(
            "constraint_metrics.py --aggregate-by-constraint-groups --use-aggregated-expected",
            output_resources={
                "constraint_group_ht": get_constraint_group_ht(
                    **common_params, path_post_fix=metrics_post_fix
                )
            },
            pipeline_input_steps=[apply_models_aggregated],
        )
    else:
        aggregate_by_constraint_groups = PipelineStepResourceCollection(
            "constraint_metrics.py --aggregate-by-constraint-groups",
            output_resources={
                "constraint_group_ht": get_constraint_group_ht(
                    **common_params, path_post_fix=metrics_post_fix
                )
            },
            pipeline_input_steps=[aggregate_per_variant_expected],
        )
    if skip_pre_rank_metrics:
        # Only the ranking is rerun, over an existing pre-rank Table. The
        # upstream metrics inputs are not read, and the pre-rank Table becomes
        # an input rather than an output.
        compute_constraint_metrics = PipelineStepResourceCollection(
            "constraint_metrics.py --compute-constraint-metrics --skip-pre-rank-metrics",
            input_resources={
                "constraint_metrics.py --compute-constraint-metrics": {
                    "pre_rank_constraint_metrics_ht": (
                        get_pre_rank_constraint_metrics_dataset(
                            **common_params,
                            path_post_fix=metrics_post_fix,
                        )
                    )
                }
            },
            output_resources={
                "constraint_metrics_ht": get_constraint_metrics_dataset(
                    **common_params, path_post_fix=metrics_post_fix
                ),
            },
        )
    else:
        compute_constraint_metrics = PipelineStepResourceCollection(
            "constraint_metrics.py --compute-constraint-metrics",
            output_resources={
                "pre_rank_constraint_metrics_ht": (
                    get_pre_rank_constraint_metrics_dataset(
                        **common_params,
                        path_post_fix=metrics_post_fix,
                    )
                ),
                "constraint_metrics_ht": get_constraint_metrics_dataset(
                    **common_params, path_post_fix=metrics_post_fix
                ),
            },
            pipeline_input_steps=[
                aggregate_by_constraint_groups,
                compute_gene_quality_metrics_step,
            ],
        )
    prepare_release = PipelineStepResourceCollection(
        "constraint_metrics.py --prepare-release",
        output_resources={
            "release_ht": get_release_constraint_ht(
                **common_params, path_post_fix=release_post_fix
            ),
        },
        pipeline_input_steps=[compute_constraint_metrics],
    )
    prepare_release_mutation_rate = PipelineStepResourceCollection(
        "constraint_metrics.py --prepare-release-mutation-rate",
        output_resources={
            "release_mutation_ht": get_release_mutation_ht(**common_params),
            "release_mutation_tsv": get_release_mutation_tsv_path(**common_params),
        },
        pipeline_input_steps=[calculate_mutation_rate],
    )
    export_release_tsv = PipelineStepResourceCollection(
        "constraint_metrics.py --export-release-tsv",
        output_resources={
            "release_tsv": get_release_constraint_tsv_path(
                **common_params, path_post_fix=release_post_fix
            ),
            "lof_threshold_tsv": get_lof_threshold_tsv_path(
                **common_params, path_post_fix=release_post_fix
            ),
        },
        pipeline_input_steps=[prepare_release],
    )
    export_release_downsampling_tsv = PipelineStepResourceCollection(
        "constraint_metrics.py --export-release-downsampling-tsv",
        output_resources={
            "release_downsampling_tsv": get_release_downsampling_tsv_path(
                **common_params, path_post_fix=release_post_fix
            ),
        },
        pipeline_input_steps=[prepare_release],
    )

    # Add all steps to the constraint pipeline resource collection.
    constraint_pipeline.add_steps(
        {
            "import_dnms": import_dnms,
            "import_genomic_features": import_genomic_features,
            "prepare_context": prepare_context,
            "preprocess_data": preprocess_data,
            "compute_gene_quality_metrics": compute_gene_quality_metrics_step,
            "calculate_gerp_cutoffs": calculate_gerp_cutoffs,
            "calculate_mutation_rate": calculate_mutation_rate,
            "create_training_set": create_training_set,
            "build_models": build_models,
            "create_rr_site_features": create_rr_site_features,
            "screen_rr_features": screen_rr_features,
            "create_rr_training_set": create_rr_training_set,
            "tune_rr_penalty": tune_rr_penalty,
            "train_rr_models": train_rr_models,
            "apply_models_per_variant": apply_models_per_variant,
            "compute_rr": compute_rr,
            "aggregate_per_variant_expected": aggregate_per_variant_expected,
            "aggregate_by_constraint_groups": aggregate_by_constraint_groups,
            "apply_models_aggregated": apply_models_aggregated,
            "compute_constraint_metrics": compute_constraint_metrics,
            "prepare_release": prepare_release,
            "prepare_release_mutation_rate": prepare_release_mutation_rate,
            "export_release_tsv": export_release_tsv,
            "export_release_downsampling_tsv": export_release_downsampling_tsv,
        }
    )

    return constraint_pipeline
