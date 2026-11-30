"""Quality control and robust scaling."""

from verymad.pp import filter, flag_mad_outliers, mad_scale, summarize_mad

__all__ = ["filter", "flag_mad_outliers", "mad_scale", "summarize_mad"]
