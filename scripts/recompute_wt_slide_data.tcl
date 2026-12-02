# Targeted recovery of regional Q + time-matched CA RMSF, ONLY from original pilots.
# Run from BML/: vmd -dispdev text -e scripts/recompute_wt_slide_data.tcl
# Or, in the VMD Tk Console from BML/: source scripts/recompute_wt_slide_data.tcl
# Never falls back to smoke tests or later multi-seed trajectories.
#
# Sources:
# - scripts/03_analyze_wt_baseline.tcl:64-98,142-188,206-209,240-250.
# - scripts/VMDextensions.tcl:391-408 (same contact implementation).
# - Yang et al. (1998), doi:10.1016/S0969-2126(98)00063-X (regions).
# - VMD measure: https://www.ks.uiuc.edu/Research/vmd/current/ug/node138.html
# - Tcl zlib: https://www.tcl-lang.org/man/tcl8.6/TclCmd/zlib.htm
#
# Does not overwrite any original table or any previous recovery output.
# It validates each original frame's global Q and backbone RMSD, full-run RMSF,
# and 400 K initial residue-contact counts before writing any recovered data.

namespace eval wt_slides {
    variable output "PRESENTAZIONE/immagini/02_wt_baseline/regenerated/recomputed"
    variable results
}

proc wt_slides::read_table {path columns} {
    set stream [open $path r]
    set rows {}
    foreach line [split [read $stream] "\n"] {
        set line [string trim $line]
        if {$line eq "" || [string index $line 0] eq "#"} { continue }
        set parts [regexp -all -inline {\S+} $line]
        if {[llength $parts] != $columns} { error "Malformed table: $path" }
        lappend rows $parts
    }
    close $stream
    return $rows
}

proc wt_slides::fingerprint {path} {
    set stream [open $path rb]
    set value 0
    while {![eof $stream]} {
        set value [zlib crc32 [read $stream 1048576] $value]
    }
    close $stream
    return [format %08x [expr {$value & 0xffffffff}]]
}

proc wt_slides::near {actual expected context} {
    # Tables were originally written to four decimals.
    if {abs($actual - $expected) > 0.000051} {
        error "$context: recomputed $actual != saved $expected. Refuse to mix analyses."
    }
}

proc wt_slides::analyze {tag} {
    variable results
    set dcd "02_wt_baseline/wt_${tag}.dcd"
    set q [read_table "02_wt_baseline/q_time_${tag}.dat" 8]
    set rmsd [read_table "02_wt_baseline/rmsd_${tag}.dat" 2]
    set rmsf [read_table "02_wt_baseline/rmsf_${tag}.dat" 2]
    set m [mol new "01_structures/2myo_wb_ionized.psf" type psf waitfor all]
    mol addfile $dcd type dcd waitfor all molid $m
    set nf [molinfo $m get numframes]
    if {$nf != [llength $q] || $nf != [llength $rmsd]} {
        error "$tag: frame count differs from saved pilot tables."
    }
    # Same wrapping/alignment convention as the original analysis; errors are fatal,
    # unlike the original silent catch around pbc wrap.
    pbc wrap -molid $m -compound residue -center com -centersel "protein" -all
    set all [atomselect $m all]
    set reference [atomselect $m "protein and backbone" frame 0]
    set backbone [atomselect $m "protein and backbone"]
    for {set f 0} {$f < $nf} {incr f} {
        $all frame $f
        $backbone frame $f
        $all move [measure fit $backbone $reference]
        set expected [lindex $rmsd $f]
        if {[lindex $expected 0] != $f} { error "$tag: nonconsecutive RMSD frames." }
        near [measure rmsd $reference $backbone] [lindex $expected 1] "$tag RMSD frame $f"
    }
    set ca [atomselect $m "protein and name CA"]
    set ids [$ca get resid]
    if {[$ca num] != 118 || [llength $rmsf] != 118} { error "$tag: wrong CA count." }
    set full_rmsf [measure rmsf $ca first 0 last [expr {$nf - 1}] step 1]
    for {set i 0} {$i < 118} {incr i} {
        set resid [expr {$i + 1}]
        if {[lindex $ids $i] != $resid || [lindex $rmsf $i 0] != $resid} {
            error "$tag: unexpected residue numbering."
        }
        near [lindex $full_rmsf $i] [lindex $rmsf $i 1] "$tag full RMSF residue $resid"
    }
    # First 1.5 ns = 0..750 at the checked 0.002 ns/frame interval, inclusive.
    set matched [measure rmsf $ca first 0 last 750 step 1]
    set matched_rows {}
    for {set i 0} {$i < 118} {incr i} {
        lappend matched_rows [format "%d %.4f" [expr {$i + 1}] [lindex $matched $i]]
    }

    set heavy [atomselect $m "protein and noh" frame 0]
    set selections [list $heavy]
    foreach bounds {{1 27} {28 60} {61 93} {94 118}} {
        lassign $bounds lo hi
        lappend selections [atomselect $m "protein and noh and resid $lo to $hi" frame 0]
    }
    set references {}
    foreach selection $selections {
        set native [prepareNativeContacts 4.5 $selection $heavy]
        if {[llength $native] == 0} { error "$tag: empty native-contact set." }
        lappend references $native
    }
    if {$tag eq "400K"} {
        foreach entry [read_table "02_wt_baseline/q_per_residue_400K.dat" 5] {
            set r [lindex $entry 0]
            set one [atomselect $m "protein and noh and resid $r" frame 0]
            set env [atomselect $m "protein and noh and not resid $r" frame 0]
            set count [llength [prepareNativeContacts 4.5 $one $env]]
            if {$count != [lindex $entry 2]} { error "400K residue $r: different native reference." }
            $one delete
            $env delete
        }
    }
    set regional_rows {}
    for {set f 0} {$f < $nf} {incr f} {
        $heavy frame $f
        set values {}
        foreach selection $selections native $references {
            $selection frame $f
            lappend values [expr {double([measureNativeContacts $native 4.5 $selection $heavy]) /
                                  [llength $native]}]
        }
        if {[lindex $q $f 0] != $f} { error "$tag: nonconsecutive Q frames." }
        near [lindex $values 0] [lindex $q $f 1] "$tag global Q frame $f"
        lappend regional_rows [format "%d %.4f %.4f %.4f %.4f %.4f" $f {*}$values]
    }
    set results($tag,regional_q) $regional_rows
    set results($tag,rmsf_matched) $matched_rows
    foreach selection $selections { $selection delete }
    foreach selection [list $all $reference $backbone $ca] { $selection delete }
    mol delete $m
}

proc wt_slides::main {} {
    variable output
    variable results
    if {![file exists "AGENTS.md"]} { error "Run from BML/." }
    if {![llength [info commands zlib]]} { error "Tcl 8.6 zlib is required for provenance." }
    set shared {scripts/recompute_wt_slide_data.tcl scripts/VMDextensions.tcl
                01_structures/2myo_wb_ionized.psf}
    foreach tag {300K 400K} {
        set inputs($tag) $shared
        foreach suffix {conf dcd} { lappend inputs($tag) "02_wt_baseline/wt_${tag}.${suffix}" }
        foreach metric {q_time rmsd rmsf} {
            lappend inputs($tag) "02_wt_baseline/${metric}_${tag}.dat"
        }
        if {$tag eq "400K"} { lappend inputs($tag) "02_wt_baseline/q_per_residue_400K.dat" }
        foreach path $inputs($tag) {
            if {![file isfile $path]} {
                error "Missing ORIGINAL pilot input: $path. Do not substitute a multi-seed DCD."
            }
        }
        # Confirm the literal configuration values this recovery expects.
        set stream [open "02_wt_baseline/wt_${tag}.conf" r]
        set configuration [read $stream]
        close $stream
        foreach {pattern description} {
            {(?m)^timestep[ \t]+2\.0[ \t]*\r?$} timestep
            {(?m)^dcdfreq[ \t]+1000[ \t;#]} dcdfreq
        } {
            if {![regexp $pattern $configuration]} { error "Review changed $tag $description." }
        }
        foreach kind {regional_q rmsf_matched} {
            if {[file exists "$output/${kind}_${tag}.dat"]} {
                error "Recovery output already exists: $output/${kind}_${tag}.dat. Preserve it."
            }
        }
    }
    uplevel #0 {source scripts/VMDextensions.tcl}
    package require pbctools
    # Both trajectories must validate before any numeric output is saved.
    foreach tag {300K 400K} {
        puts "Checking original $tag pilot and recomputing Yang regional Q + matched RMSF..."
        analyze $tag
    }
    file mkdir $output
    foreach tag {300K 400K} {
        set metadata "# schema wt_slide_data_v1\n# regions 1-27 28-60 61-93 94-118\n"
        append metadata "# reference DCD_frame_0_per_temperature\n# cutoff_A 4.5\n"
        append metadata "# rmsf_window_ns 0 1.5\n"
        foreach path $inputs($tag) {
            append metadata "# source_crc32 $path [fingerprint $path]\n"
        }
        foreach kind {regional_q rmsf_matched} {
            set path "$output/${kind}_${tag}.dat"
            set stream [open $path {WRONLY CREAT EXCL}]
            puts -nonewline $stream $metadata
            if {$kind eq "regional_q"} {
                puts $stream "# Frame Q_all Q_Nterm Q_Repeat1 Q_Repeat2 Q_Cterm"
            } else {
                puts $stream "# Resid RMSF_CA_A"
            }
            puts $stream [join $results($tag,$kind) "\n"]
            close $stream
            puts "Saved $path"
        }
    }
    puts "Recovery complete. Run python3 scripts/plot_wt_presentation.py --require-all"
}

wt_slides::main
