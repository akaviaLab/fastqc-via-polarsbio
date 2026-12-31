"""Per base sequence quality."""

from __future__ import annotations

import polars as pl

from fastqc_pb.aggregate import Tables
from fastqc_pb.config import Config
from fastqc_pb.grouping import base_groups, group_label
from fastqc_pb.limits import Limits
from fastqc_pb.modules._common import grade_low_is_bad
from fastqc_pb.types import ModuleResult, Status

NAME = "Per base sequence quality"
#: Column names (FastQC header order) and dtypes of the result table.
SCHEMA = pl.Schema(
    {
        "Base": pl.String,
        "Mean": pl.Float64,
        "Median": pl.Float64,
        "Lower Quartile": pl.Float64,
        "Upper Quartile": pl.Float64,
        "10th Percentile": pl.Float64,
        "90th Percentile": pl.Float64,
    }
)

#: Percentile columns (in ``SCHEMA`` order) and which percentile each one is.
PERCENTILES = {
    "Median": 50,
    "Lower Quartile": 25,
    "Upper Quartile": 75,
    "10th Percentile": 10,
    "90th Percentile": 90,
}


def get_bin_df(tables: Tables, cfg: Config) -> pl.DataFrame:
    """Generate a DataFrame containing bin sizes, starts and ends.

    This function creates a bin DataFrame continaing bin position, start and Base,
    where group starts and ends are based  on :func:`~fastqc_pb.grouping.base_groups`
    which takes ``max_length``,
                ``cfg.nogroup``;
    It lists one row per position for all bases in each bin, so the start and Base are
    identical, and can be used for grouping.
    ``Base`` is :func:`~fastqc_pb.grouping.group_label` of the bin's ``(start, end)``.

    Parameters
    ----------
    tables : Tables
        Aggregates from ``compute_tables``.
    cfg : Config
        Run options.

    Returns
    -------
    pl.DataFrame
        a DataFrame with position (UInt32), start (UInt32) and Base (String label as
        described above).
    """
    bin_groups = base_groups(tables.max_length, cfg.nogroup)
    bin_rows = [
        (position, start, group_label(start, end))
        for start, end in bin_groups
        for position in range(start, end + 1)
    ]
    bin_df = pl.DataFrame(
        bin_rows,
        orient="row",
        schema={"position": pl.UInt32, "start": pl.UInt32, "Base": pl.String},
    )
    return bin_df


def compute(tables: Tables, cfg: Config, limits: Limits) -> ModuleResult | None:
    """Compute the Per base sequence quality module.

    Phred = ``qchar - tables.encoding.offset``. For each **position**: the mean, plus the
    50/25/75/10/90th percentiles, which can all come from one ``group_by`` on the position.

    A position's ``p``-th percentile follows FastQC's ``QualityCount.getPercentile``: with
    ``n`` bases at the position, ``threshold = n * p // 100`` (integer arithmetic). Walk the
    scores in ascending order; the percentile is the first one whose cumulative count is
    ``>= threshold``. There is no interpolation. Example: 51 bases of Q20 and 50 of Q40 have
    median 20 (threshold 50) and upper quartile 40 (threshold 75).

    A bin's value is the plain average of its positions' values (FastQC does this, not a
    pooled percentile), with two FastQC 0.12.1 rules (checked with ``javap``):

    * **Mean**: average over the bin's positions that have at least 1 base
      (0.0 if none).
    * **Percentiles**: average over the bin's positions with **more than 100** bases.
      If no position in the bin has > 100 bases, the value is ``NaN``. So files with
      <= 100 reads have NaN in every percentile column.

    Returns
    -------
    result : ModuleResult or None
        ``None`` when ``tables.max_length`` is 0, i.e. there are no reads or only
        zero-length ones (FastQC omits the module). Otherwise ``name=NAME``, table schema
        :data:`SCHEMA`. One row per bin from
        :func:`~fastqc_pb.grouping.base_groups` of ``max_length``, ``cfg.nogroup``; ``Base`` is
        :func:`~fastqc_pb.grouping.group_label` of the bin's ``(start, end)``.

        ``status``: ``"fail"`` if any bin has lower quartile < ``quality_base_lower.error``
        or median < ``quality_base_median.error``; ``"warn"`` likewise with the warn
        thresholds; otherwise ``"pass"``. NaN values are skipped.
    """
    if tables.max_length == 0:
        return None

    n = pl.col("count").sum()
    running = pl.col("count").cum_sum()
    per_position = (
        tables.pos_qual.with_columns(phred=pl.col("qchar").cast(pl.Int64) - tables.encoding.offset)
        .sort("position", "phred")
        .group_by("position", maintain_order=True)
        .agg(
            n.alias("n"),
            ((pl.col("phred") * pl.col("count")).sum() / n).alias("Mean"),
            *(
                pl.col("phred").filter(running >= n * p // 100).first().alias(name)
                for name, p in PERCENTILES.items()
            ),
        )
    )

    bin_df = get_bin_df(tables, cfg)

    per_bin = (
        bin_df.join(per_position, on="position", how="left")
        .with_columns(
            pl.when(pl.col("n") > 100).then(pl.col(PERCENTILES.keys()))
        )  # This nulls the columns when n NOT greater than 100
        .group_by(pl.col("start"), pl.col("Base"))
        .agg(pl.col(["Mean", *list(PERCENTILES.keys())]).mean())
        .sort("start")
        .with_columns(
            pl.col("Mean").fill_null(strategy="zero"),
            pl.col(PERCENTILES.keys()).fill_null(float("nan")),
        )
        .select(SCHEMA.keys())
    )

    status_lower_quarter_quality_base = grade_low_is_bad(
        value=per_bin.select(pl.col("Lower Quartile").min()).item(),
        warn=limits["quality_base_lower"]["warn"],
        error=limits["quality_base_lower"]["error"],
    )
    status_median_quality_base = grade_low_is_bad(
        value=per_bin.select(pl.col("Median").min()).item(),
        warn=limits["quality_base_median"]["warn"],
        error=limits["quality_base_median"]["error"],
    )

    def unify_two_statuses(status1: Status, status2: Status) -> Status:
        """_Take two status and return the worst of them.

        It will return pass if both pass, warn if at least one warns and
        there are no failed statuses, and fail otherwise.

        Parameters
        ----------
        status1 : Status
            _A "pass", "warn" or "fail" string
        status2 : Status
            __A "pass", "warn" or "fail" string

        Returns
        -------
        Status
            __A "pass", "warn" or "fail" string
        """
        if status1 == "fail" or status2 == "fail":
            return "fail"
        if status1 == status2:
            return status1
        return "warn"

    status_quality_base = unify_two_statuses(
        status_lower_quarter_quality_base, status_median_quality_base
    )

    return ModuleResult(name=NAME, status=status_quality_base, table=per_bin)
