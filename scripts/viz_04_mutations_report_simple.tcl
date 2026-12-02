# ==============================================================================
# Figure semplici per il report: matched WT -> singolo mutante FoldX.
# Nuovo script indipendente: non esegue/modifica i visualizzatori precedenti.
#
# Da BML/, in una NUOVA sessione VMD grafica vuota:
#   source scripts/viz_04_mutations_report_simple.tcl
#   ::mutreport::show K37L WT
#   ::mutreport::show K37L MUT
#   ::mutreport::render_all
#
# Output: sei pannelli PNG + tre miniature + tre tavole SVG auto-contenute.
# I titoli sono testo SVG esterno alle strutture, non etichette VMD sovrapposte.
# PNG: TachyonInternal -> PPM -> Tk 8.6, senza Python/ImageMagick.
# Le geometrie molecolari sono raster; solo impaginazione e testi sono vettoriali.
#
# Fonti:
# - report/03_mutation_hypothesis_and_screening.md: stile neutro, confronto matched,
#   cutoff grafico 5 A e interpretazione prudente di modelli statici.
# - 03_mutations/final_models_pdb/: coordinate/identita' effettive.
# - scripts/07_run_foldx_buildmodel.py, righe 129-167: esportazione delle coppie.
# - viz_01_structure_and_mask.tcl: confini regionali, stile NewCartoon.
#   La miniatura usa la palette richiesta successivamente: 0/1/7/11.
# - VMD User's Guide, mol/atomselect, measure, molinfo, matrici, render:
#   https://www.ks.uiuc.edu/Research/vmd/current/ug/node120.html
#   https://www.ks.uiuc.edu/Research/vmd/current/ug/node138.html
#   https://www.ks.uiuc.edu/Research/vmd/current/ug/node142.html
#   https://www.ks.uiuc.edu/Research/vmd/current/ug/node194.html
#   https://www.ks.uiuc.edu/Research/vmd/current/ug/node147.html
#   https://www.ks.uiuc.edu/Research/vmd/current/ug/node83.html
# - Tk photo PPM/PNG: https://www.tcl-lang.org/man/tcl8.6/TkCmd/photo.htm
# - Tcl base64: https://www.tcl-lang.org/man/tcl8.6/TclCmd/binary.htm
# - SVG image/layout: https://www.w3.org/TR/SVG2/embedded.html#ImageElement
#
# Nessun H/contatto/H-bond/carica aggiunto. Solo fit rigidi in memoria.
# Nomi atomici standard verificati permettono di assegnare gli elementi mancanti.
# Sorgenti PDB/PSF, simulazioni, report e immagini precedenti restano invariati.
# ==============================================================================

if {[llength [molinfo list]] || [namespace exists ::mutreport]} {
    error "Aprire una nuova sessione VMD vuota. Nessuna molecola esistente viene cancellata."
}
package require Tk 8.6
if {[lsearch -exact [render list] TachyonInternal] < 0 ||
        [lsearch -exact [render formats TachyonInternal] PPM] < 0} {
    error "Servono VMD grafico, Tk >=8.6 e TachyonInternal con output PPM."
}

namespace eval ::mutreport {
    variable outdir "PRESENTAZIONE/immagini/regenerated/mutations_report_simple"
    variable modeldir "03_mutations/final_models_pdb"
    variable requested_viewport {1600 1200}
    variable cutoff 5.0
    variable max_neighbors 2
    variable order {K37L T103L H68G}
    variable regions {{1 27 0} {28 60 1} {61 93 7} {94 118 11}}
    variable owned {}
    variable current {}
    variable viewport
    variable d
    variable specs [dict create \
        K37L [dict create site 37 old LYS new LEU span {32 45} \
            title "K37L | Lysine to leucine" region "First central repeat" \
            wt_lines {"Long side chain" "Terminal amino group"} \
            mut_lines {"Shorter, branched side chain" "Aliphatic leucine"}] \
        T103L [dict create site 103 old THR new LEU span {99 107} \
            title "T103L | Threonine to leucine" region "C-terminal region" \
            wt_lines {"Hydroxyl oxygen: OG1" "Polar threonine side chain"} \
            mut_lines {"Branched carbon side chain" "No hydroxyl group"}] \
        H68G [dict create site 68 old HIS new GLY span {64 71} \
            title "H68G | Histidine to glycine" region "Second central repeat" \
            wt_lines {"Imidazole ring" "Nitrogen-containing side chain"} \
            mut_lines {"No carbon side chain" "Backbone heavy atoms only"}]]
}

proc ::mutreport::atoms {id selection fields} {
    set s [atomselect $id $selection frame 0]
    try { return [$s get $fields] } finally { $s delete }
}

proc ::mutreport::point {id r name} {
    set rows [atoms $id "protein and chain A and resid $r and name $name" {x y z}]
    if {[llength $rows] != 1} { error "Atomo assente/non univoco: mol $id A:${r}:${name}." }
    return [lindex $rows 0]
}

proc ::mutreport::resname {id r} {
    set rows [atoms $id "protein and chain A and resid $r and name CA" resname]
    if {[llength $rows] != 1} { error "Residuo non univoco A:$r in mol $id." }
    return [lindex $rows 0]
}

proc ::mutreport::load_model {path} {
    variable owned
    if {![file isfile $path]} { error "Coppia singola incompleta: manca $path. Nessun fallback implicito al triplo." }
    set id [mol new $path type pdb waitfor all]
    lappend owned $id
    mol delrep 0 $id
    mol off $id
    set expected {}
    for {set r 1} {$r <= 118} {incr r} { lappend expected [list A $r] }
    if {[atoms $id "protein and name CA" {chain resid}] ne $expected} {
        error "Attesi CA ordinati e univoci A:1..118 in $path."
    }
    return $id
}

proc ::mutreport::check_target {id r expected} {
    if {[resname $id $r] ne $expected} { error "Identita' errata al sito $r: atteso $expected." }
    set required [dict get [dict create \
        LYS {N CA C O CB CG CD CE NZ} LEU {N CA C O CB CG CD1 CD2} \
        THR {N CA C O CB OG1 CG2} HIS {N CA C O CB CG ND1 CD2 CE1 NE2} \
        GLY {N CA C O}] $expected]
    set selection "protein and chain A and resid $r and noh"
    set names [atoms $id $selection name]
    if {[lsort $names] ne [lsort $required]} { error "Atomi inattesi/incompleti in $expected$r: $names." }
    set mapping [dict create N N CA C C C O O CB C CG C CD C CE C NZ N \
        CD1 C CD2 C OG1 O CG2 C ND1 N CE1 C NE2 N]
    set elements {}
    set repairs {}
    foreach name $names element [atoms $id $selection element] {
        set correct [dict get $mapping $name]
        if {$element ne $correct} {
            if {$element ni {X {}}} { error "Elemento noto in conflitto: $expected$r/$name = $element." }
            lappend repairs [list $name $element $correct]
        }
        lappend elements $correct
    }
    if {[llength $repairs]} {
        set s [atomselect $id $selection frame 0]
        try {
            set before [$s get {x y z}]
            $s set element $elements
            if {[$s get {x y z}] ne $before || [$s get element] ne $elements} {
                error "Verifica metadati/coordinate fallita per $expected$r."
            }
        } finally { $s delete }
        puts "INFO $expected$r: [llength $repairs] elementi X assegnati da nomi verificati, solo in memoria."
    }
    return $repairs
}

proc ::mutreport::fit {mobile reference} {
    set text "protein and chain A and name CA and not resid 37 68 103"
    set a [atomselect $mobile $text]
    set b [atomselect $reference $text]
    set all [atomselect $mobile all]
    try {
        if {[$a num] != 115 || [$a get {chain resid name}] ne [$b get {chain resid name}]} {
            error "Corrispondenza dei CA di fit non valida."
        }
        set matrix [measure fit $a $b]
        $all move $matrix
        return [list $matrix [measure rmsd $a $b]]
    } finally { $a delete; $b delete; $all delete }
}

# Distanze fra ATOMI PESANTI DI CATENA LATERALE, non fra backbone adiacenti.
proc ::mutreport::sc_distance {id site other} {
    set base "protein and chain A and noh and not name N CA C O OXT OT1 OT2"
    set a [atoms $id "$base and resid $site" {name x y z}]
    set b [atoms $id "$base and resid $other" {name x y z}]
    if {![llength $a] || ![llength $b]} { return {NA NA NA} }
    set best {Inf NA NA}
    foreach aa $a {
        foreach bb $b {
            set distance [veclength [vecsub [lrange $aa 1 3] [lrange $bb 1 3]]]
            if {$distance < [lindex $best 0]} { set best [list $distance [lindex $aa 0] [lindex $bb 0]] }
        }
    }
    return $best
}

proc ::mutreport::rep {id selection style color} {
    set index [molinfo $id get numreps]
    mol representation {*}$style
    mol selection $selection
    mol color {*}$color
    mol material AOChalky
    mol addrep $id
    mol showrep $id $index off
    return $index
}

# Frame calcolato dall'ingombro UNITO, con un unico centro per WT e mutante.
proc ::mutreport::fit_frame {ids selection rotation center} {
    variable viewport
    set extent_x 0.0
    set extent_y 0.0
    foreach id $ids {
        foreach p [atoms $id $selection {x y z}] {
            set q [vectrans $rotation [vecsub $p $center]]
            set extent_x [expr {max($extent_x, abs([lindex $q 0]))}]
            set extent_y [expr {max($extent_y, abs([lindex $q 1]))}]
        }
    }
    set aspect [expr {double([lindex $viewport 0]) / [lindex $viewport 1]}]
    set height [expr {max(2.0*$extent_y + 3.0, (2.0*$extent_x + 3.0)/$aspect)}]
    set s [expr {1.8 / $height}]
    set scale [list [list $s 0 0 0] [list 0 $s 0 0] [list 0 0 $s 0] {0 0 0 1}]
    return [list [transoffset [vecscale -1 $center]] $rotation $scale [transidentity]]
}

proc ::mutreport::prepare {name} {
    variable d
    variable specs
    variable modeldir
    variable order
    variable regions
    variable cutoff
    variable max_neighbors
    set spec [dict get $specs $name]
    set site [dict get $spec site]
    set d($name,site) $site
    foreach state {WT MUT} stem {2myo_matched_WT_for_ 2myo_mut_} {
        set path "$modeldir/${stem}${name}.pdb"
        set d($name,$state,path) $path
        set id [load_model $path]
        set d($name,$state) $id
        mol rename $id "Report_${name}_${state}"
    }
    set wt $d($name,WT)
    set mut $d($name,MUT)
    foreach r {37 68 103} expected {LYS HIS THR} {
        if {[resname $wt $r] ne $expected} { error "Riferimento WT inatteso a $r per $name." }
    }
    set changed {}
    for {set r 1} {$r <= 118} {incr r} {
        if {[resname $wt $r] ne [resname $mut $r]} { lappend changed $r }
    }
    if {$changed ne [list $site]} { error "${name}: attesa solo la mutazione $site, trovate $changed." }
    foreach state {WT MUT} key {old new} {
        set d($name,$state,elements) [check_target $d($name,$state) $site [dict get $spec $key]]
    }
    # Tutti i WT nello stesso riferimento, poi ciascun mutante sul PROPRIO WT.
    set wt_matrix [transidentity]
    set wt_rmsd 0.0
    if {$name ne [lindex $order 0]} {
        lassign [fit $wt $d([lindex $order 0],WT)] wt_matrix wt_rmsd
    }
    set d($name,WT,fit) [list $wt_matrix $wt_rmsd]
    set d($name,MUT,fit) [fit $mut $wt]

    set ranked {}
    # Per H68G: niente vicini in bastoncini, per isolare anello e backbone.
    if {$name ne "H68G" && $max_neighbors > 0} {
        for {set r 1} {$r <= 118} {incr r} {
            if {abs($r - $site) <= 1} { continue }
            set dw [sc_distance $wt $site $r]
            set dm [sc_distance $mut $site $r]
            if {[lindex $dw 0] eq "NA" || [lindex $dm 0] eq "NA"} { continue }
            set score [expr {min([lindex $dw 0], [lindex $dm 0])}]
            if {$score <= $cutoff} { lappend ranked [list $score $r $dw $dm] }
        }
    }
    set d($name,ranked) [lsort -real -index 0 $ranked]
    set context {}
    foreach row [lrange $d($name,ranked) 0 [expr {$max_neighbors - 1}]] {
        lappend context [lindex $row 1]
    }
    set d($name,context) $context
    lassign [dict get $spec span] first last
    set backbone {}
    for {set r $first} {$r <= $last} {incr r} { lappend backbone $r }
    foreach r $context {
        for {set n [expr {max(1,$r-1)}]} {$n <= min(118,$r+1)} {incr n} { lappend backbone $n }
    }
    set backbone [lsort -integer -unique $backbone]
    set d($name,backbone) $backbone
    set target "protein and chain A and resid $site and noh"
    # Una sola N terminale per LYS e una sola O per THR: evidenziare la chimica,
    # non i gruppi peptidici. Per HIS/GLY mostrare il backbone in ENTRAMBI.
    if {$name ne "H68G"} { append target " and not name N C O OXT OT1 OT2" }
    set d($name,target_selection) $target
    foreach state {WT MUT} {
        set id $d($name,$state)
        set detail [list [rep $id "protein and chain A and resid [join $backbone { }]" \
            {NewCartoon 0.22 20.0 3.6 0} {ColorID 32}]]
        if {[llength $context]} {
            lappend detail [rep $id "protein and chain A and noh and resid [join $context { }] and not name N C O OXT OT1 OT2" \
                {Licorice 0.10 20.0 20.0} {ColorID 30}]
        }
        lappend detail [rep $id $target {Licorice 0.27 24.0 24.0} {Element}]
        set d($name,$state,detail_reps) $detail
    }
    set map_reps {}
    foreach region $regions {
        lassign $region first last cid
        lappend map_reps [rep $wt "protein and chain A and resid $first to $last" \
            {NewCartoon 0.30 20.0 4.1 0} [list ColorID $cid]]
    }
    lappend map_reps [rep $wt "protein and chain A and resid $site and name CA" \
        {VDW 0.45 20.0} {ColorID 16}]
    set d($name,map_reps) $map_reps
    set ca [point $wt $site CA]
    switch $name {
        K37L {
            set x [vecnorm [vecsub [point $wt $site NZ] $ca]]
            set helper [vecsub [point $wt $site C] [point $wt $site N]]
        }
        T103L {
            set x [vecnorm [vecsub [point $wt $site OG1] [point $wt $site CB]]]
            set helper [vecsub [point $wt $site C] $ca]
        }
        H68G {
            set cg [point $wt $site CG]
            set x [vecnorm [vecsub [point $wt $site ND1] $cg]]
            set helper [vecsub [point $wt $site CD2] $cg]
        }
    }
    set z [veccross $x $helper]
    if {[veclength $z] < 1.0e-6} { error "$name: riferimenti camera collineari." }
    set z [vecnorm $z]
    set y [vecnorm [veccross $z $x]]
    set rotation [list [concat $x 0] [concat $y 0] [concat $z 0] {0 0 0 1}]
    set visible "protein and chain A and noh and ((resid $site [join $context { }]) or \
        (resid [join $backbone { }] and name N CA C O))"
    set d($name,detail_view) [fit_frame [list $wt $mut] $visible $rotation $ca]
    set s [atomselect $wt "protein and chain A and name CA"]
    try { set center [measure center $s] } finally { $s delete }
    set map_rotation [transmult [transaxis x -15] [transaxis y 25] [transaxis z 5]]
    set d($name,map_view) [fit_frame [list $wt] "protein and chain A and name CA" $map_rotation $center]
    puts [format "%s pronto | singolo matched | RMSD CA mutante %.6f A | contesto: %s" \
        $name [lindex $d($name,MUT,fit) 1] $context]
}

proc ::mutreport::apply_view {name state mode} {
    variable d
    variable order
    variable owned
    variable viewport
    variable requested_viewport
    variable current
    if {$name ni $order || $state ni {WT MUT} || $mode ni {detail map}} { error "Vista non valida." }
    if {$mode eq "map" && $state ne "WT"} { error "La miniatura usa il matched WT." }
    if {[display get size] ne $viewport} {
        error "Viewport cambiata: ripristinare la richiesta originale con 'display resize $requested_viewport', poi 'display update ui'."
    }
    if {[lsort -integer [molinfo list]] ne [lsort -integer $owned]} {
        error "Molecole estranee/mancanti nella sessione: nessuna scena contaminata viene esportata."
    }
    rotate stop
    foreach id $owned { mol off $id }
    set id $d($name,$state)
    for {set i 0} {$i < [molinfo $id get numreps]} {incr i} { mol showrep $id $i off }
    set matrices $d($name,${mode}_view)
    if {$mode eq "detail"} {
        foreach model {WT MUT} {
            molinfo $d($name,$model) set {center_matrix rotate_matrix scale_matrix global_matrix} $matrices
        }
        if {[molinfo $d($name,WT) get {center_matrix rotate_matrix scale_matrix global_matrix}] ne \
                [molinfo $d($name,MUT) get {center_matrix rotate_matrix scale_matrix global_matrix}]} {
            error "$name: camera WT/MUT non identica."
        }
        set reps $d($name,$state,detail_reps)
    } else {
        molinfo $id set {center_matrix rotate_matrix scale_matrix global_matrix} $matrices
        set reps $d($name,map_reps)
    }
    foreach i $reps { mol showrep $id $i on }
    mol top $id
    mol on $id
    set current [list $name $state $mode]
    display update
}

proc ::mutreport::show {name state} { apply_view $name $state detail }
proc ::mutreport::locate {name} { apply_view $name WT map }

proc ::mutreport::save_view {} {
    variable d
    variable current
    if {![llength $current]} { error "Nessuna vista attiva." }
    rotate stop
    lassign $current name state mode
    set d($name,${mode}_view) [molinfo $d($name,$state) get \
        {center_matrix rotate_matrix scale_matrix global_matrix}]
    apply_view $name $state $mode
    puts "Vista $name/$mode memorizzata. La vista locale resta condivisa WT/MUT."
}

proc ::mutreport::new_file {path} {
    set f [open $path {WRONLY CREAT EXCL}]
    fconfigure $f -encoding utf-8 -translation lf
    return $f
}

proc ::mutreport::csv {f values} {
    set line {}
    foreach value $values { lappend line "\"[string map [list "\"" "\"\""] $value]\"" }
    puts $f [join $line ,]
}

proc ::mutreport::capture {png} {
    set ppm "[file rootname $png].ppm"
    if {[file exists $png] || [file exists $ppm]} { error "Non sovrascrivo $png o il suo intermedio." }
    render format TachyonInternal PPM
    render aasamples TachyonInternal 12
    render aosamples TachyonInternal 24
    render TachyonInternal $ppm {}
    if {![file isfile $ppm] || ![file size $ppm]} { error "PPM non generato: $ppm" }
    set photo [image create photo -file $ppm -format ppm]
    try {
        set size [list [image width $photo] [image height $photo]]
        $photo write $png -format png
    } finally { image delete $photo }
    file delete -- $ppm
    puts "PNG: $png ($size pixel)"
    return $size
}

proc ::mutreport::xml {text} {
    return [string map [list "&" "&amp;" "<" "&lt;" ">" "&gt;" "\"" "&quot;"] $text]
}

proc ::mutreport::svg_text {f x y size text {color "#334155"} {weight 400}} {
    puts $f "<text x=\"$x\" y=\"$y\" font-size=\"$size\" fill=\"$color\" font-weight=\"$weight\">[xml $text]</text>"
}

proc ::mutreport::svg_image {f path x y width height} {
    set input [open $path rb]
    try { set encoded [binary encode base64 [read $input]] } finally { close $input }
    puts $f "<image x=\"$x\" y=\"$y\" width=\"$width\" height=\"$height\" preserveAspectRatio=\"xMidYMid meet\" xlink:href=\"data:image/png;base64,$encoded\"/>"
}

proc ::mutreport::color_hex {id} {
    lassign [colorinfo rgb $id] r g b
    return [format "#%02x%02x%02x" [expr {round(255*$r)}] [expr {round(255*$g)}] [expr {round(255*$b)}]]
}

proc ::mutreport::context_names {name} {
    variable d
    set labels {}
    foreach r $d($name,context) { lappend labels "[resname $d($name,WT) $r]$r" }
    return [join $labels ", "]
}

# Tavola 1280x850: testi vettoriali, tre immagini molecolari REALI incorporate.
proc ::mutreport::compose {name} {
    variable outdir
    variable specs
    variable d
    set spec [dict get $specs $name]
    set site $d($name,site)
    set f [new_file "$outdir/${name}_pair.svg"]
    try {
        puts $f {<?xml version="1.0" encoding="UTF-8"?>}
        puts $f {<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="1280" height="850" viewBox="0 0 1280 850" role="img" aria-labelledby="title description">}
        puts $f "<title id=\"title\">[xml [dict get $spec title]]: matched WT and single mutant</title>"
        puts $f {<desc id="description">Aligned static FoldX models. The left inset locates the site; the two main panels share orientation, center and scale. No interaction lines are drawn.</desc>}
        puts $f {<rect width="1280" height="850" fill="white"/><g font-family="Arial, Helvetica, sans-serif">}
        svg_text $f 54 62 32 [dict get $spec title] "#0f172a" 700
        svg_text $f 54 98 17 "Matched FoldX models | same camera | chemical change, not a stability result" "#64748b"
        puts $f {<path d="M54 122H1226" stroke="#e2e8f0" stroke-width="1.5"/>}
        svg_text $f 54 180 13 "LOCATION" "#64748b" 700
        svg_image $f "$outdir/panels/${name}_location.png" 40 205 198 288
        svg_text $f 54 510 17 "Position $site" "#0f172a" 700
        svg_text $f 54 537 14 [dict get $spec region]
        svg_text $f 54 562 12 "Black marker: site C-alpha" "#64748b"
        foreach x {54 148 54 148} y {594 594 622 622} cid {0 1 7 11} label {N-term AR1 AR2 C-term} {
            puts $f "<rect x=\"$x\" y=\"[expr {$y-12}]\" width=\"13\" height=\"13\" rx=\"3\" fill=\"[color_hex $cid]\"/>"
            svg_text $f [expr {$x+19}] $y 12 $label "#64748b"
        }
        foreach state {WT MUT} x {270 770} heading {"(A) Matched WT" "(B) Single mutant"} key {wt_lines mut_lines} {
            puts $f "<rect x=\"$x\" y=\"150\" width=\"450\" height=\"520\" rx=\"18\" fill=\"white\" stroke=\"#e2e8f0\" stroke-width=\"1.5\"/>"
            svg_text $f [expr {$x+24}] 190 22 $heading "#0f172a" 700
            svg_text $f [expr {$x+24}] 218 17 "[resname $d($name,$state) $site]$site" "#64748b"
            svg_image $f "$outdir/panels/${name}_${state}.png" [expr {$x+12}] 235 426 330
            set y 610
            foreach line [dict get $spec $key] {
                svg_text $f [expr {$x+24}] $y 17 $line
                incr y 26
            }
        }
        # Freccia di sostituzione FRA pannelli: non e' un'interazione molecolare.
        puts $f {<path d="M734 385L749 400L734 415" fill="none" stroke="#94a3b8" stroke-width="4" stroke-linecap="round" stroke-linejoin="round"/>}
        puts $f {<rect x="54" y="700" width="1172" height="104" rx="14" fill="#f8fafc"/>}
        svg_text $f 74 731 15 "Target atoms" "#475569" 700
        foreach x {207 282 357} cid {2 0 1} element {C N O} {
            puts $f "<circle cx=\"$x\" cy=\"726\" r=\"6\" fill=\"[color_hex $cid]\"/>"
            svg_text $f [expr {$x+13}] 731 15 $element
        }
        set context [context_names $name]
        if {$context eq ""} {
            svg_text $f 440 731 15 "No surrounding side chains: focus on the target." "#64748b"
        } else {
            puts $f "<circle cx=\"440\" cy=\"726\" r=\"6\" fill=\"[color_hex 30]\"/>"
            svg_text $f 455 731 15 "Context shown: $context" "#64748b"
        }
        svg_text $f 74 760 14 "Light-gray cartoon: local backbone. Context is selected geometrically, not identified as a favorable interaction." "#64748b"
        svg_text $f 74 785 14 "Static models illustrate chemical substitutions; they do not demonstrate stabilization." "#64748b"
        if {$name eq "H68G"} {
            set note "Backbone heavy atoms are explicit in BOTH target residues; no artificial glycine side chain is added."
        } else {
            set note "Targets show the side chain plus C-alpha. Hydrogen atoms and atomic charges are not added."
        }
        svg_text $f 54 833 12 $note "#64748b"
        puts $f {</g></svg>}
    } finally { close $f }
}

proc ::mutreport::write_metadata {name sizes} {
    variable outdir
    variable d
    variable viewport
    variable cutoff
    set f [new_file "$outdir/${name}_provenance.csv"]
    try {
        csv $f {state input_pdb target element_repairs fit_CA_RMSD_A png_pixels target_selection context_resids}
        foreach state {WT MUT} size [lrange $sizes 0 1] {
            csv $f [list $state $d($name,$state,path) \
                "[resname $d($name,$state) $d($name,site)]$d($name,site)" \
                $d($name,$state,elements) [lindex $d($name,$state,fit) 1] $size \
                $d($name,target_selection) $d($name,context)]
        }
    } finally { close $f }
    set f [new_file "$outdir/${name}_geometry.csv"]
    try {
        csv $f {context_residue minimum_either_A WT_min_sidechain_A WT_target_atom WT_context_atom MUT_min_sidechain_A MUT_target_atom MUT_context_atom drawn}
        foreach row $d($name,ranked) {
            lassign $row score r dw dm
            csv $f [concat [list "[resname $d($name,WT) $r]$r" $score] $dw $dm \
                [list [expr {[lsearch -exact $d($name,context) $r] >= 0}]]]
        }
    } finally { close $f }
    set f [new_file "$outdir/${name}_camera.dat"]
    try {
        puts $f "# Matrici locali IDENTICHE per WT/MUT; miniatura separata."
        puts $f "vmd_version [vmdinfo version]"
        puts $f "tk_version [package provide Tk]"
        puts $f "viewport $viewport"
        puts $f "png_pixels $sizes"
        puts $f "projection [display get projection]"
        puts $f "display_height [display get height]"
        puts $f "cutoff_sidechain_A $cutoff"
        puts $f "local_backbone_resids $d($name,backbone)"
        puts $f "detail_view $d($name,detail_view)"
        puts $f "map_view $d($name,map_view)"
        puts $f "WT_alignment $d($name,WT,fit)"
        puts $f "MUT_alignment $d($name,MUT,fit)"
    } finally { close $f }
}

proc ::mutreport::write_caption {name} {
    variable outdir
    variable d
    variable cutoff
    set f [new_file "$outdir/${name}_caption.md"]
    try {
        set link "../$outdir/${name}_pair.svg"
        puts $f "## $name"
        puts $f ""
        puts $f "!\[Matched WT and $name single mutant\]($link)"
        puts $f ""
        puts $f "*Matched FoldX BuildModel structures for $name: (A) matched WT and (B) single mutant, aligned and displayed with identical local cameras. The left inset locates residue $d($name,site). The local backbone is light gray; target carbon, nitrogen and oxygen are dark gray, blue and red, respectively.*"
        puts $f ""
        set context [context_names $name]
        if {$context ne ""} {
            puts $f "*The same limited context ($context) is shown in light cyan in both panels, selected by side-chain heavy-atom proximity within $cutoff A in at least one model; this does not establish favorable interactions.*"
        } elseif {$name eq "H68G"} {
            puts $f "*Surrounding side chains are omitted to emphasize the target. Backbone heavy atoms are shown for both HIS68 and GLY68; glycine has no carbon side chain.*"
        } else {
            puts $f "*Surrounding side chains are omitted to emphasize the target side chain and C-alpha.*"
        }
        puts $f ""
        puts $f "*These static models illustrate the chemical substitution, not a demonstrated stabilizing mechanism. Hydrogen atoms and charges were not added.*"
        puts $f ""
        puts $f "### PNG alternative if the report viewer does not display embedded SVG images"
        puts $f ""
        puts $f "| Matched WT | Single mutant |"
        puts $f "| :---: | :---: |"
        puts $f "| !\[WT\](../$outdir/panels/${name}_WT.png) | !\[$name\](../$outdir/panels/${name}_MUT.png) |"
    } finally { close $f }
}

proc ::mutreport::preflight {names} {
    variable outdir
    foreach name $names {
        set files [list "${name}_pair.svg" "${name}_provenance.csv" "${name}_geometry.csv" \
            "${name}_camera.dat" "${name}_caption.md"]
        foreach state {WT MUT location} {
            lappend files "panels/${name}_${state}.png" "panels/${name}_${state}.ppm"
        }
        foreach file $files {
            if {[file exists "$outdir/$file"]} { error "Non sovrascrivo $outdir/$file. Per una nuova versione cambiare outdir." }
        }
    }
}

proc ::mutreport::render_pair {name} {
    variable outdir
    variable order
    if {$name ni $order} { error "Uso: ::mutreport::render_pair K37L|T103L|H68G" }
    preflight [list $name]
    file mkdir "$outdir/panels"
    set sizes {}
    foreach state {WT MUT} {
        show $name $state
        lappend sizes [capture "$outdir/panels/${name}_${state}.png"]
    }
    if {[lindex $sizes 0] ne [lindex $sizes 1]} { error "$name: risoluzioni dei due pannelli diverse." }
    locate $name
    lappend sizes [capture "$outdir/panels/${name}_location.png"]
    compose $name
    write_metadata $name $sizes
    write_caption $name
    show $name WT
    puts "Tavola pronta: $outdir/${name}_pair.svg"
}

proc ::mutreport::finish {} {
    variable outdir
    variable order
    foreach name $order {
        foreach suffix {pair.svg caption.md} {
            if {![file isfile "$outdir/${name}_$suffix"]} { error "Esportare prima tutte le coppie: manca $name/$suffix." }
        }
    }
    foreach file {index.html report_figures.md} {
        if {[file exists "$outdir/$file"]} { error "Non sovrascrivo $outdir/$file." }
    }
    set f [new_file "$outdir/index.html"]
    try {
        puts $f {<!doctype html><html lang="en"><meta charset="utf-8"><title>Myotrophin: matched mutation pairs</title>}
        puts $f {<style>body{margin:0;padding:24px;background:#edf1f5;font-family:Arial,sans-serif}main{max-width:1280px;margin:auto}section{margin-bottom:24px;background:white}img{display:block;width:100%;height:auto}@media print{body{padding:0;background:white}section{break-after:page;margin:0}@page{size:A4 landscape;margin:8mm}}</style><main>}
        foreach name $order { puts $f "<section><img src=\"${name}_pair.svg\" alt=\"[xml $name] matched structural comparison\"></section>" }
        puts $f {</main></html>}
    } finally { close $f }
    set f [new_file "$outdir/report_figures.md"]
    try {
        puts $f "# Replacement figure blocks for report/03_mutation_hypothesis_and_screening.md"
        puts $f ""
        puts $f "Copy only the desired figure block. Relative image links below are written for a Markdown file inside report/, not for this helper file. Review captions before replacing the old figures. No report file is edited automatically."
        puts $f ""
        foreach name $order {
            set input [open "$outdir/${name}_caption.md" r]
            puts $f "### Figure block: $name"
            puts $f {```markdown}
            try { puts $f [read $input] } finally { close $input }
            puts $f {```}
            puts $f ""
        }
    } finally { close $f }
    puts "Galleria: $outdir/index.html"
    puts "Blocchi per il report: $outdir/report_figures.md"
}

proc ::mutreport::render_all {} {
    variable order
    variable outdir
    preflight $order
    foreach file {index.html report_figures.md} {
        if {[file exists "$outdir/$file"]} { error "File di riepilogo gia' presente: $file." }
    }
    foreach name $order { render_pair $name }
    finish
}

# --- L'utente esegue l'inizializzazione; nessun rendering parte con source. ---
set ::mutreport::probe [image create photo -width 1 -height 1]
try { $::mutreport::probe data -format png } finally {
    image delete $::mutreport::probe
    unset ::mutreport::probe
}
color Display Background white
display backgroundgradient off
axes location Off
display projection Orthographic
display depthcue off
display antialias on
display ambientocclusion on
display nearclip set 0.01
display farclip set 100.0
display height 2.0
catch {display rendermode GLSL}
# Solo ID dedicati: non cambiare blu/rosso/verde/viola delle regioni.
color change rgb 32 0.84 0.86 0.88
color change rgb 30 0.62 0.82 0.84
color Element C gray
color Element N blue
color Element O red
display resize {*}$::mutreport::requested_viewport
display update ui
set ::mutreport::viewport [display get size]
foreach name $::mutreport::order { ::mutreport::prepare $name }
::mutreport::show K37L WT
puts "\nSCENE SEMPLICI PRONTE, nessuna immagine salvata con source."
puts "Risoluzione nativa della finestra: $::mutreport::viewport pixel; niente ingrandimenti artificiali."
puts "Vista: ::mutreport::show K37L WT | ::mutreport::show K37L MUT"
puts "Mappa: ::mutreport::locate K37L"
puts "Dopo rotazione/zoom manuale: ::mutreport::save_view"
puts "Export singolo: ::mutreport::render_pair K37L"
puts "Export completo: ::mutreport::render_all"
puts "Output: $::mutreport::outdir\n"
