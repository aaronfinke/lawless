#
#  lawless keyword template (CCP4i)
#  RESOLUTION_KEY, REFINE_KEY, SCALES_KEY, SD_KEY and OUTPUT_TYPE_KEY are
#  assembled in lawless_run.
#
#  No "-" continuation lines: the aimless keyword reader does not join them,
#  so "resolution -" followed by "high 2" silently loses the limit and
#  "exclude batch -" is a syntax error (both also true of CCP4's own aimless
#  template).  Every keyword is written on one line.
#

{ [IfSet $TITLE] } title $TITLE

# Run mode
{ [StringSame $RUN_MODE LAMBDAONLY] } lambdaonly
{ [StringSame $RUN_MODE ONLYMERGE] } onlymerge

# Radiation type
{ [StringSame $PROBE NEUTRON] } probe neutron $PROBE_INSTRUMENT

{ [StringSame $ANOMALOUS_MODE ON] } anomalous on
{ [StringSame $ANOMALOUS_MODE OFF] } anomalous off

# Exclusions
{ [IfSet $RESOLUTION_KEY] } resolution $RESOLUTION_KEY

IF { $EXCLUDE_BATCH && $N_EXCLUDE_BATCH > 0 }
 LOOP I 1 $N_EXCLUDE_BATCH
  { [StringSame $EXCLUDE_BATCH_DEFINE($I) LIST] } exclude batch $EXCLUDE_BATCH_LIST($I)
  { [StringSame $EXCLUDE_BATCH_DEFINE($I) RANGE] } exclude batch $EXCLUDE_BATCH_FIRST($I) to $EXCLUDE_BATCH_LAST($I)
 ENDLOOP
ENDIF

$ICERING_NONE icering none

# Laue wavelength normalisation
IF { [StringSame $LAUE_NORM CHEBYSHEV] }
 LOOP N 1 $N_CHEB
  1 laue normchebyshev $CHEB_DEGREE($N) $CHEB_LMIN($N) $CHEB_LMAX($N)
 ENDLOOP
ENDIF
IF { [StringSame $LAUE_NORM GPR] }
 1 laue normgpr $GPR_LMIN $GPR_LMAX
 $GPR_LENGTH_SET laue normgprlength $GPR_LENGTH
 $GPR_BINS_SET laue normgprbins $GPR_BINS
 { [StringSame $GPR_KERNEL MATERN] } laue normgprmatern
 $GPR_PERRUN laue normgprperrun
 1 laue normgprweight $GPR_WEIGHT
ENDIF
{ ![StringSame $LAUE_NORM NONE] } laue normlamref $NORMLAMREF

$LORENTZ lorentz $LORENTZ_POWER

# Scale model
{ [IfSet $SCALES_KEY] } scales $SCALES_KEY

{ [IfSet $REFINE_KEY] } refine $REFINE_KEY

$REJECT_SET reject $REJECT_SDMAX

{ [IfSet $SD_KEY] } sdcorrection $SD_KEY

# Output
1 output mtz $OUTPUT_TYPE_KEY
{ !$PLOT_GNUPLOT } plot nognuplot
{ !$PLOT_XMGR } plot noxmgr
