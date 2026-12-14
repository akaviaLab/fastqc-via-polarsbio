import polars as pl  # noqa: D100 CPY001

from fastqc_pb.reader import scan_reads

bam_lf = scan_reads("/home/uridavid/Code/fastqc-via-polarsbio/tests/data/synthetic/reads_bam.bam")

read_hist_query = (
    bam_lf.with_columns(
        qchar=pl.col("quality_scores").str.to_uppercase().str.split(""),
        base=pl.col("sequence").str.split(""),
    )
    .explode("base", "qchar")
    .with_columns(
        qchar=pl.col("qchar").cast(pl.Binary).bin.reinterpret(dtype=pl.UInt8).cast(pl.UInt32)
    )
    .group_by(["name", "description"])
    .agg(
        pl.col("base").count().alias("length").cast(pl.UInt32),
        pl.col("base")
        .filter(pl.col("base").is_in(["C", "G"]))
        .count()
        .alias("gc_count")
        .cast(pl.UInt32),
        pl.col("base").filter(pl.col("base").is_in("N")).count().alias("n_count").cast(pl.UInt32),
        pl.col("qchar").mean().alias("mean_qchar").cast(pl.UInt32),
    )
    .select("length", "gc_count", "n_count", "mean_qchar")
    .group_by(["length", "gc_count", "n_count", "mean_qchar"])
    .len("count")
    .cast(pl.UInt64)
)

print("Pause")
