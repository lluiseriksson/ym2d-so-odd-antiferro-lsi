import Lake
open Lake DSL

package ym2d_so_odd_antiferro where
  moreLeanArgs := #["-DwarningAsError=true"]

@[default_target]
lean_lib YM2DSOOddAntiferro where
  roots := #[`YM2DSOOddAntiferro]

