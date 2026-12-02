# ======================================================================
# lawless.tcl --
#
# CCP4i task interface for lawless: scaling and merging of Laue and
# neutron data (a derivative of Aimless).
#
# Installed into the user's private area ($HOME/.CCP4/CCP4I_TOP) by
# gui/ccp4i/install.sh in the lawless source tree.  Nothing here touches
# the main CCP4 installation.
# ======================================================================

#--------------------------------------------------------------------
proc lawless_setup { typedefname arrayname } {
#--------------------------------------------------------------------
  upvar #0 $typedefname typedef

  set typedef(_lawless_run_mode) { menu {
      "scale and merge" \
      "wavelength normalisation only (LAMBDAONLY)" \
      "merge only, no scaling (ONLYMERGE)" }
    { FULL LAMBDAONLY ONLYMERGE } }

  set typedef(_lawless_probe) { menu { "X-rays" "neutrons" } { XRAY NEUTRON } }

  set typedef(_lawless_instrument) { menu {
      "time-of-flight Laue" \
      "reactor quasi-Laue" }
    { TOF QUASILAUE } }

  set typedef(_lawless_anomalous) { menu {
      "program default" \
      "separate I+ and I- (ANOMALOUS ON)" \
      "merge Friedel pairs (ANOMALOUS OFF)" }
    { DEFAULT ON OFF } }

  set typedef(_lawless_output) { menu {
      "merged intensities" \
      "scaled unmerged intensities" \
      "both merged and unmerged" }
    { MERGED UNMERGED BOTH } }

  set typedef(_lawless_pointless_mode) { menu {
      "only sort the file (COPY)" \
      "determine Laue and space group" }
    { COPY SYMMETRY } }

  set typedef(_lawless_batch_define) { menu { "list" "range" } { LIST RANGE } }

  set typedef(_lawless_laue_norm) { menu {
      "none (monochromatic data)" \
      "Chebyshev polynomials (NORMCHEBYSHEV)" \
      "Gaussian process (NORMGPR)" }
    { NONE CHEBYSHEV GPR } }

  set typedef(_lawless_gpr_kernel) { menu {
      "squared exponential" \
      "Matern 3/2" }
    { SE MATERN } }

  set typedef(_lawless_gpr_weight) { menu {
      "expected sigma (EXPECTED)" \
      "measured sigma (MEASURED)" }
    { EXPECTED MEASURED } }

  set typedef(_lawless_scales_mode) { menu {
      "program default" \
      "constant (one scale per run)" \
      "one scale per batch" \
      "smoothed along rotation" }
    { DEFAULT CONSTANT BATCH ROTATION } }

  set typedef(_lawless_bfactor) { menu { "program default" "on" "off" } \
    { DEFAULT ON OFF } }

  set typedef(_lawless_correction) { menu {
      "none" \
      "secondary beam" \
      "absorption" }
    { NONE SECONDARY ABSORPTION } }

  set typedef(_lawless_sd_mode) { menu {
      "program default" \
      "refine (REFINE)" \
      "do not refine (NOREFINE)" }
    { DEFAULT REFINE NOREFINE } }

  return 1
}

#--------------------------------------------------------------------
proc lawless_run { arrayname } {
#--------------------------------------------------------------------
# Check the input and build the composite keyword strings used by the
# template.  Returning 0 stops the job.

  upvar #0 $arrayname array

  # --- executables
  set exe [string trim $array(LAWLESS_EXE)]
  if { $exe == "" || ![file executable $exe] } {
    WarningMessage "The lawless executable \"$exe\" does not exist or is\
not executable.  Set its path in the Input/Output Files folder."
    return 0
  }
  if { $array(RUN_POINTLESS) } {
    set pexe [string trim $array(POINTLESS_EXE)]
    if { [file pathtype $pexe] != "relative" && ![file executable $pexe] } {
      WarningMessage "The POINTLESS executable \"$pexe\" does not exist or\
is not executable."
      return 0
    }
  }

  # --- output type
  switch -- [GetValue $arrayname OUTPUT_TYPE] {
    MERGED   { set array(OUTPUT_TYPE_KEY) "merged" }
    UNMERGED { set array(OUTPUT_TYPE_KEY) "unmerged nomerged" }
    default  { set array(OUTPUT_TYPE_KEY) "merged unmerged" }
  }

  # --- wavelength normalisation
  set norm [GetValue $arrayname LAUE_NORM]
  if { $norm != "NONE" } {
    if { ![IfSet $array(NORMLAMREF)] } {
      WarningMessage "A reference wavelength (NORMLAMREF) is needed for\
wavelength normalisation."
      return 0
    }
    set lref $array(NORMLAMREF)
  }
  if { $norm == "CHEBYSHEV" } {
    if { $array(N_CHEB) < 1 || $array(N_CHEB) > 5 } {
      WarningMessage "Give between 1 and 5 Chebyshev wavelength ranges."
      return 0
    }
    set ranges {}
    set inrange 0
    for { set n 1 } { $n <= $array(N_CHEB) } { incr n } {
      set deg $array(CHEB_DEGREE,$n)
      set lo  $array(CHEB_LMIN,$n)
      set hi  $array(CHEB_LMAX,$n)
      if { ![IfSet $deg] || ![IfSet $lo] || ![IfSet $hi] } {
        WarningMessage "Wavelength range $n is incomplete: give the degree\
and both wavelength limits."
        return 0
      }
      if { $deg < 0 } {
        WarningMessage "Wavelength range $n: the degree must not be negative."
        return 0
      }
      if { $lo >= $hi } {
        WarningMessage "Wavelength range $n: the lower limit must be below\
the upper limit."
        return 0
      }
      foreach r $ranges {
        if { $lo < [lindex $r 1] && $hi > [lindex $r 0] } {
          WarningMessage "Wavelength range $n ($lo - $hi A) overlaps\
another range.  Ranges may touch but not overlap."
          return 0
        }
      }
      lappend ranges [list $lo $hi]
      if { $lref >= $lo && $lref <= $hi } { set inrange 1 }
    }
    if { !$inrange } {
      WarningMessage "The reference wavelength $lref A is outside every\
Chebyshev range, so the curve will not be normalised to 1 there.\
Continuing anyway."
    }
  } elseif { $norm == "GPR" } {
    if { ![IfSet $array(GPR_LMIN)] || ![IfSet $array(GPR_LMAX)] ||
         $array(GPR_LMIN) >= $array(GPR_LMAX) } {
      WarningMessage "Give a valid wavelength range for the Gaussian-process\
normalisation (lower limit below upper limit)."
      return 0
    }
  }
  if { [GetValue $arrayname RUN_MODE] == "LAMBDAONLY" && $norm == "NONE" } {
    WarningMessage "Wavelength-normalisation-only mode needs a Chebyshev or\
Gaussian-process normalisation."
    return 0
  }

  # --- RESOLUTION and REFINE lines (one line each: no continuations)
  set key ""
  if { $array(EXCLUDE_RESOLUTION) } {
    if { [IfSet $array(EXCLUDE_RESOLUTION_MIN)] } {
      append key " low $array(EXCLUDE_RESOLUTION_MIN)"
    }
    if { [IfSet $array(EXCLUDE_RESOLUTION_MAX)] } {
      append key " high $array(EXCLUDE_RESOLUTION_MAX)"
    }
  }
  set array(RESOLUTION_KEY) [string trim $key]

  set key ""
  if { $array(CYCLES_SET) }   { append key " cycles $array(CYCLES)" }
  if { $array(PARALLEL_SET) } { append key " parallel $array(NPROCS)" }
  set array(REFINE_KEY) [string trim $key]

  # --- batch exclusions must be complete
  if { $array(EXCLUDE_BATCH) } {
    for { set n 1 } { $n <= $array(N_EXCLUDE_BATCH) } { incr n } {
      if { [GetValue $arrayname EXCLUDE_BATCH_DEFINE,$n] == "LIST" } {
        set ok [IfSet $array(EXCLUDE_BATCH_LIST,$n)]
      } else {
        set ok [IfSet $array(EXCLUDE_BATCH_FIRST,$n) $array(EXCLUDE_BATCH_LAST,$n)]
      }
      if { !$ok } {
        WarningMessage "Batch exclusion $n is incomplete."
        return 0
      }
    }
  }

  # --- SCALES line
  set key ""
  switch -- [GetValue $arrayname SCALES_MODE] {
    CONSTANT { append key " constant" }
    BATCH    { append key " batch" }
    ROTATION { append key " rotation spacing $array(SCALES_SPACING)" }
  }
  switch -- [GetValue $arrayname SCALES_CORRECTION] {
    SECONDARY  { append key " secondary $array(SECONDARY_LMAX)" }
    ABSORPTION { append key " absorption $array(SECONDARY_LMAX)" }
  }
  switch -- [GetValue $arrayname SCALES_BFACTOR] {
    ON  { append key " bfactor on" }
    OFF { append key " bfactor off" }
  }
  set array(SCALES_KEY) [string trim $key]

  # --- SDCORRECTION line.  SDLAMBDA goes last: a number straight after it
  # is read as its scale, so the SD parameters must come before it.
  set key ""
  switch -- [GetValue $arrayname SD_MODE] {
    REFINE   { append key " refine" }
    NOREFINE { append key " norefine" }
  }
  if { $array(SD_VALUES_SET) } {
    append key " $array(SD_FAC) $array(SD_B) $array(SD_ADD)"
  }
  if { $array(SD_LAMBDA) } {
    if { $norm == "NONE" } {
      WarningMessage "The wavelength term in the SD correction (SDLAMBDA)\
needs a reference wavelength: choose a wavelength normalisation."
      return 0
    }
    append key " sdlambda"
    if { $array(SD_LAMBDA_SCALE_SET) } { append key " $array(SD_LAMBDA_SCALE)" }
  }
  set array(SD_KEY) [string trim $key]

  # --- ctruncate only makes sense with merged output
  if { [GetValue $arrayname OUTPUT_TYPE] == "UNMERGED" } {
    set array(DO_TRUNCATE) 0
  } else {
    set array(DO_TRUNCATE) $array(RUN_TRUNCATE)
  }

  return 1
}

#-----------------------------------------------------------------------
proc LawlessChebRange { arrayname counter } {
#-----------------------------------------------------------------------
  upvar #0 $arrayname array

  CreateLine line \
    message "Chebyshev polynomial in log w(lambda) over one wavelength range (LAUE NORMCHEBYSHEV)" \
    label "Degree" \
    widget CHEB_DEGREE -width 4 \
    label "from" \
    widget CHEB_LMIN -width 8 \
    label "to" \
    widget CHEB_LMAX -width 8 \
    label "A"
}

#-----------------------------------------------------------------------
proc LawlessExcludeBatch { arrayname counter } {
#-----------------------------------------------------------------------
  upvar #0 $arrayname array

  CreateLine line \
    message "Define a list or range of batches to be excluded altogether (EXCLUDE BATCH)" \
    label "Exclude a" \
    widget EXCLUDE_BATCH_DEFINE \
    label "of batches:" \
    widget EXCLUDE_BATCH_LIST \
    toggle_display EXCLUDE_BATCH_DEFINE,$counter open LIST

  CreateLine line \
    message "Define a list or range of batches to be excluded altogether (EXCLUDE BATCH)" \
    label "Exclude a" \
    widget EXCLUDE_BATCH_DEFINE \
    label "of batches from" \
    widget EXCLUDE_BATCH_FIRST \
    label "to" \
    widget EXCLUDE_BATCH_LAST \
    toggle_display EXCLUDE_BATCH_DEFINE,$counter open RANGE
}

#-----------------------------------------------------------------------
proc lawless_task_window { arrayname } {
#-----------------------------------------------------------------------
  upvar #0 $arrayname array

  if { [CreateTaskWindow $arrayname \
        "Scale and merge Laue or neutron data - Lawless" "Lawless" \
        [list \
           "Wavelength Normalisation" \
           "Resolution and Batch Exclusions" \
           "Scaling Protocol" \
           "Refinement and Outlier Rejection" \
           "SD Correction" \
           "Plot Files" ] ] == 0 } return

  # install.sh puts lawless.html in $HOME/.CCP4/CCP4I_HELP/programs,
  # which SetProgramHelpFile finds through SearchPath HELP
  SetProgramHelpFile lawless

#=PROTOCOL==============================================================

  OpenFolder protocol

  CreateTitleLine line TITLE

  CreateLine line \
    message "Full scaling, wavelength normalisation only, or merging of already scaled data" \
    label "Run mode" \
    widget RUN_MODE

  CreateLine line \
    message "Radiation type: changes defaults and wording only, every change is listed in the log (PROBE)" \
    label "Radiation" \
    widget PROBE \
    label "on a" \
    widget PROBE_INSTRUMENT \
    label "instrument" \
    toggle_display PROBE open NEUTRON

  CreateLine line \
    message "Radiation type: changes defaults and wording only, every change is listed in the log (PROBE)" \
    label "Radiation" \
    widget PROBE \
    toggle_display PROBE open XRAY

  CreateLine line \
    message "Anomalous pairs for outlier rejection and merging statistics (ANOMALOUS)" \
    label "Anomalous pairs:" \
    widget ANOMALOUS_MODE

  CreateLine line \
    message "Type of reflection file output (OUTPUT MTZ)" \
    label "Output" \
    widget OUTPUT_TYPE

  OpenSubFrame frame -toggle_display OUTPUT_TYPE open [list MERGED BOTH]
  CreateLine line \
    message "Run ctruncate on the merged intensities to give amplitudes and Wilson statistics" \
    widget RUN_TRUNCATE \
    label "Run ctruncate on the merged data to give structure amplitudes"
  CloseSubFrame

#=FILES=================================================================

  OpenFolder file

  CreateInputFileLine line \
    "Unmerged MTZ file with a per-observation wavelength column (LAMBDA, LAM or WAVELENGTH)" \
    "MTZ in " \
    HKLIN DIR_HKLIN \
    -fileout HKLOUT DIR_HKLOUT "_scaled"

  CreateOutputFileLine line \
    "Merged output MTZ; the unmerged file gets _unmerged appended" \
    "MTZ out" \
    HKLOUT DIR_HKLOUT

  CreateLine line \
    message "Full path to the lawless executable" \
    label "lawless executable" \
    widget LAWLESS_EXE -width 50

  CreateLine line \
    message "Sort (or determine symmetry) with POINTLESS first.  Needs POINTLESS newer than 1.13.6, which drops the LAMBDA column" \
    widget RUN_POINTLESS \
    label "Run POINTLESS first to" \
    widget POINTLESS_MODE \
    toggle_display RUN_POINTLESS open 1

  CreateLine line \
    message "Sort (or determine symmetry) with POINTLESS first.  Needs POINTLESS newer than 1.13.6, which drops the LAMBDA column" \
    widget RUN_POINTLESS \
    label "Run POINTLESS first (input is not yet sorted)" \
    toggle_display RUN_POINTLESS open 0

  OpenSubFrame frame -toggle_display RUN_POINTLESS open 1
  CreateLine line \
    message "POINTLESS 1.13.6 (CCP4 9) drops the wavelength column; use 1.16.1 or newer" \
    label "    POINTLESS executable" \
    widget POINTLESS_EXE -width 46
  CloseSubFrame

#=Wavelength normalisation==============================================

  OpenFolder 1

  CreateLine line \
    message "Laue wavelength normalisation w(lambda); needs a wavelength column in HKLIN (LAUE)" \
    label "Normalise the incident spectrum with" \
    widget LAUE_NORM

  OpenSubFrame frame -toggle_display LAUE_NORM hide NONE
  CreateLine line \
    message "Wavelength at which w(lambda) = 1 (LAUE NORMLAMREF)" \
    label "Reference wavelength" \
    widget NORMLAMREF -width 8 \
    label "A"
  CloseSubFrame

  OpenSubFrame frame -toggle_display LAUE_NORM open CHEBYSHEV
  CreateLine line \
    label "Up to 5 non-overlapping ranges, each its own polynomial in log w.  Two ranges suit a bandpass discontinuity." -italic
  CreateExtendingFrame N_CHEB LawlessChebRange \
    "Add a wavelength range with its own Chebyshev polynomial" \
    "Add wavelength range" \
    [list CHEB_DEGREE CHEB_LMIN CHEB_LMAX]
  CloseSubFrame

  OpenSubFrame frame -toggle_display LAUE_NORM open GPR
  CreateLine line \
    message "Wavelength range of the Gaussian-process fit (LAUE NORMGPR)" \
    label "Fit from" \
    widget GPR_LMIN -width 8 \
    label "to" \
    widget GPR_LMAX -width 8 \
    label "A with a" \
    widget GPR_KERNEL \
    label "kernel"
  CreateLine line \
    message "Fix the length scale instead of choosing it by marginal likelihood (LAUE NORMGPRLENGTH)" \
    widget GPR_LENGTH_SET -toggleon \
    label "Fix length scale at" \
    widget GPR_LENGTH -width 8 \
    label "A" \
    message "Nominal number of equal-count training bins, default 50 (LAUE NORMGPRBINS)" \
    widget GPR_BINS_SET -toggleon \
    label "Training bins" \
    widget GPR_BINS -width 5
  CreateLine line \
    message "Weight the training samples by expected or measured sigma (LAUE NORMGPRWEIGHT)" \
    label "Sample weights from" \
    widget GPR_WEIGHT
  CreateLine line \
    message "Fit each run a residual curve on top of the global one (LAUE NORMGPRPERRUN)" \
    widget GPR_PERRUN \
    label "Fit a residual w(lambda) for each run"
  CloseSubFrame

  CreateLine line \
    message "I' = I sin^2(theta) / lambda^p.  Off by default: check the integration program has not already applied it (LORENTZ)" \
    widget LORENTZ \
    label "Apply Lorentz correction on input, I sin^2(theta)/lambda^p, with p =" \
    widget LORENTZ_POWER -width 5 \
    label "(0 Laue, 4 TOF)"

#=Exclusions============================================================

  OpenFolder 2 closed

  CreateLine line \
    message "Resolution limits applied to all data (RESOLUTION)" \
    widget EXCLUDE_RESOLUTION -toggleon \
    label "Use data between" \
    widget EXCLUDE_RESOLUTION_MIN -width 7 \
    label "and" \
    widget EXCLUDE_RESOLUTION_MAX -width 7 \
    label "A"

  CreateLine line \
    message "Define a list or range of batches to be excluded altogether" \
    widget EXCLUDE_BATCH \
    label "Exclude selected batches"

  OpenSubFrame frame -toggle_display EXCLUDE_BATCH open 1
  CreateExtendingFrame N_EXCLUDE_BATCH LawlessExcludeBatch \
    "Select batches to be excluded altogether" \
    "Add batches" \
    [list EXCLUDE_BATCH_DEFINE EXCLUDE_BATCH_LIST \
          EXCLUDE_BATCH_FIRST EXCLUDE_BATCH_LAST]
  CloseSubFrame

  CreateLine line \
    message "Do not exclude ice-ring regions (ICERING NONE)" \
    widget ICERING_NONE \
    label "Keep observations in ice-ring regions"

#=Scaling protocol======================================================

  OpenFolder 3 closed

  CreateLine line \
    label "For neutron Laue: one scale per batch, no B-factor.  PROBE NEUTRON makes batch mode the default." -italic

  CreateLine line \
    message "Primary scale model (SCALES)" \
    label "Primary scales" \
    widget SCALES_MODE \
    label "with spacing" \
    widget SCALES_SPACING -width 5 \
    label "degrees" \
    toggle_display SCALES_MODE open ROTATION

  CreateLine line \
    message "Primary scale model (SCALES)" \
    label "Primary scales" \
    widget SCALES_MODE \
    toggle_display SCALES_MODE hide ROTATION

  CreateLine line \
    message "Relative B-factor (SCALES BFACTOR)" \
    label "Relative B-factor" \
    widget SCALES_BFACTOR

  CreateLine line \
    message "Spherical-harmonic correction; needs valid orientation (UMAT) and a ROT column (SCALES SECONDARY | ABSORPTION)" \
    label "Surface correction" \
    widget SCALES_CORRECTION \
    label "with maximum order" \
    widget SECONDARY_LMAX -width 3 \
    toggle_display SCALES_CORRECTION hide NONE

  CreateLine line \
    message "Spherical-harmonic correction; needs valid orientation (UMAT) and a ROT column (SCALES SECONDARY | ABSORPTION)" \
    label "Surface correction" \
    widget SCALES_CORRECTION \
    toggle_display SCALES_CORRECTION open NONE

#=Refinement and rejection==============================================

  OpenFolder 4 closed

  CreateLine line \
    message "Number of refinement cycles; in LAMBDAONLY mode this is the wavelength pass (REFINE CYCLES)" \
    widget CYCLES_SET -toggleon \
    label "Refinement cycles" \
    widget CYCLES -width 4

  CreateLine line \
    message "Use several threads in scaling refinement (REFINE PARALLEL)" \
    widget PARALLEL_SET -toggleon \
    label "Parallel refinement with" \
    widget NPROCS -width 4 \
    label "threads"

  CreateLine line \
    message "Rejection limit in units of SD (REJECT)" \
    widget REJECT_SET -toggleon \
    label "Reject outliers beyond" \
    widget REJECT_SDMAX -width 5 \
    label "SD"

#=SD correction=========================================================

  OpenFolder 5 closed

  CreateLine line \
    message "sigma' = SdFac sqrt(sigma^2 + SdB I + (SdAdd I)^2) (SDCORRECTION)" \
    label "SD correction parameters:" \
    widget SD_MODE

  CreateLine line \
    message "Starting (or fixed, with NOREFINE) SD correction parameters" \
    widget SD_VALUES_SET -toggleon \
    label "SdFac" \
    widget SD_FAC -width 6 \
    label "SdB" \
    widget SD_B -width 6 \
    label "SdAdd" \
    widget SD_ADD -width 6

  CreateLine line \
    message "Per-run wavelength factor (lambda/lambda_ref)^SdLam on sigma; lambda_ref is NORMLAMREF (SDCORRECTION SDLAMBDA)" \
    widget SD_LAMBDA \
    label "Fit a wavelength term (SDLAMBDA)" \
    widget SD_LAMBDA_SCALE_SET -toggleon \
    label "damping factor on the exponent" \
    widget SD_LAMBDA_SCALE -width 5 \
    toggle_display SD_LAMBDA open 1

  CreateLine line \
    message "Per-run wavelength factor (lambda/lambda_ref)^SdLam on sigma; lambda_ref is NORMLAMREF (SDCORRECTION SDLAMBDA)" \
    widget SD_LAMBDA \
    label "Fit a wavelength term (SDLAMBDA)" \
    toggle_display SD_LAMBDA open 0

#=Plots=================================================================

  OpenFolder 6 closed

  CreateLine line \
    message "gnuplot scripts: LAMBDANORM.plt and .plt copies of NORMPLOT, ANOMPLOT, CORRELPLOT, ROGUEPLOT (PLOT GNUPLOT)" \
    widget PLOT_GNUPLOT \
    label "Write gnuplot scripts (LAMBDANORM.plt and others)"

  CreateLine line \
    message "xmgrace plot files NORMPLOT, ANOMPLOT, CORRELPLOT, ROGUEPLOT (PLOT XMGR)" \
    widget PLOT_XMGR \
    label "Write xmgrace plot files"
}
