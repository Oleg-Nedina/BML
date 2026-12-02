# ==============================================================================
# Come le figure originali in report/03_mutation_hypothesis_and_screening.md:
# proteina intera grigia, sito evidenziato, contesto ciano entro 5 A.
#
# Da BML/, anche nella sessione VMD corrente:
#   source scripts/viz_04_mutations_like_report.tcl
#   mutview K37L WT
#   mutview K37L MUT
#   mutrender
#
# Nessun resize/controllo bloccante della finestra, nessun SVG.
# Le molecole precedenti vengono nascoste, NON cancellate.
# Ogni mutrender crea una nuova cartella con sei PNG, note e blocchi Markdown.
#
# Fonti: report citato (figure 2-4); coppie singole final_models_pdb;
# scripts/07_run_foldx_buildmodel.py, righe 129-167 (esportazione matched).
# VMD User's Guide, mol/atomselect, measure fit, molinfo, matrici, render:
# https://www.ks.uiuc.edu/Research/vmd/current/ug/node120.html
# https://www.ks.uiuc.edu/Research/vmd/current/ug/node138.html
# https://www.ks.uiuc.edu/Research/vmd/current/ug/node142.html
# https://www.ks.uiuc.edu/Research/vmd/current/ug/node126.html
# https://www.ks.uiuc.edu/Research/vmd/current/ug/node194.html
# https://www.ks.uiuc.edu/Research/vmd/current/ug/node147.html
# https://www.ks.uiuc.edu/Research/vmd/current/ug/node83.html
# PNG senza ImageMagick: https://www.tcl-lang.org/man/tcl8.6/TkCmd/photo.htm
#
# Solo fit rigidi in memoria. Nessun input, coordinata su disco, H, carica
# o interazione aggiunti. Il raggio grafico non dimostra contatti favorevoli.
# ==============================================================================

if {[namespace exists ::plainmut]} {
    if {[info exists ::plainmut::ready] && $::plainmut::ready} {
        puts "Gia' caricato. Usa: mutview K37L WT | mutview K37L MUT | mutrender"
        return
    }
    # Recuperare il caso in cui TUTTE le coppie sono gia' caricate/allineate
    # e solo l'inizializzazione della camera della vecchia versione e' fallita.
    set ::plainmut::resume 1
    foreach tag {K37L T103L H68G} {
        if {![info exists ::plainmut::data($tag,view)]} { set ::plainmut::resume 0 }
        foreach state {WT MUT} {
            if {![info exists ::plainmut::data($tag,$state)]} {
                set ::plainmut::resume 0
            } elseif {[lsearch -exact [molinfo list] $::plainmut::data($tag,$state)] < 0} {
                set ::plainmut::resume 0
            }
        }
    }
    if {!$::plainmut::resume} {
        error "Coppie caricate solo parzialmente: invia l'errore iniziale; per riprovare usare una nuova sessione VMD."
    }
    puts "Riutilizzo le tre coppie gia' allineate; reinizializzo solo le viste."
} else {
    foreach cmd {mutview mutrender} {
        if {[llength [info commands ::$cmd]]} { error "Comando $cmd gia' definito: non lo sovrascrivo." }
    }
    namespace eval ::plainmut { variable resume 0 }
}
package require Tk 8.6
if {[lsearch -exact [render list] TachyonInternal] < 0 ||
        [lsearch -exact [render formats TachyonInternal] PPM] < 0} {
    error "Per il PNG servono TachyonInternal/PPM e Tk >=8.6."
}
namespace eval ::plainmut {
    variable folder "PRESENTAZIONE/immagini/regenerated/mutations_like_report"
    variable order {K37L T103L H68G}
    variable previous
    if {![info exists previous]} { set previous {} }
    variable current {}
    variable ready 0
    variable data
    variable colors [dict create K37L red T103L blue H68G orange]
}

proc ::plainmut::get {id selection fields} {
    set s [atomselect $id $selection frame 0]
    try { return [$s get $fields] } finally { $s delete }
}
proc ::plainmut::point {id r atom} {
    set p [get $id "protein and chain A and resid $r and name $atom" {x y z}]
    if {[llength $p] != 1} { error "Atomo non univoco: A:${r}:${atom}." }
    return [lindex $p 0]
}
proc ::plainmut::target_elements {id site expected} {
    set text "protein and chain A and resid $site and noh"
    set needed [dict get [dict create LYS {N CA C O CB CG CD CE NZ} \
        LEU {N CA C O CB CG CD1 CD2} THR {N CA C O CB OG1 CG2} \
        HIS {N CA C O CB CG ND1 CD2 CE1 NE2} GLY {N CA C O}] $expected]
    if {[get $id "chain A and resid $site and name CA" resname] ne $expected ||
            [lsort [get $id $text name]] ne [lsort $needed]} {
        error "Identita'/atomi inattesi per $expected$site."
    }
    # Mappa esplicita, applicata solo al residuo standard appena verificato.
    set mapping [dict create N N CA C C C O O CB C CG C CD C CE C NZ N \
        CD1 C CD2 C OG1 O CG2 C ND1 N CE1 C NE2 N]
    set elements {}
    set repairs {}
    foreach name [get $id $text name] old [get $id $text element] {
        set element [dict get $mapping $name]
        if {$old ne $element} {
            if {$old ni {X {}}} { error "Elemento noto in conflitto: $expected$site/$name." }
            lappend repairs [list $name $old $element]
        }
        lappend elements $element
    }
    if {[llength $repairs]} {
        set s [atomselect $id $text frame 0]
        try {
            set xyz [$s get {x y z}]
            $s set element $elements
            if {[$s get {x y z}] ne $xyz || [$s get element] ne $elements} {
                error "Verifica degli elementi fallita per $expected$site."
            }
        } finally { $s delete }
    }
    return $repairs
}
proc ::plainmut::addrep {id selection style coloring} {
    mol representation {*}$style
    mol selection $selection
    mol color {*}$coloring
    mol material AOChalky
    mol addrep $id
}

proc ::plainmut::load_pair {name site wtname mutname} {
    variable data
    foreach state {WT MUT} prefix {2myo_matched_WT_for_ 2myo_mut_} expected [list $wtname $mutname] {
        set path "03_mutations/final_models_pdb/${prefix}${name}.pdb"
        if {![file isfile $path]} { error "Modello singolo necessario assente: $path" }
        set id [mol new $path type pdb waitfor all]
        mol rename $id "Report_original_style_${name}_${state}"
        mol delrep 0 $id
        mol off $id
        set data($name,$state) $id
        set data($name,$state,path) $path
        set keys {}
        for {set r 1} {$r <= 118} {incr r} { lappend keys [list A $r] }
        if {[get $id "protein and name CA" {chain resid}] ne $keys} {
            error "Attesi CA univoci e ordinati A:1..118 in $path."
        }
        set data($name,$state,elements) [target_elements $id $site $expected]
    }
    set wt $data($name,WT)
    set mut $data($name,MUT)
    foreach r {37 68 103} expected {LYS HIS THR} {
        if {[get $wt "protein and chain A and resid $r and name CA" resname] ne $expected} {
            error "Riferimento WT inatteso a $r per $name."
        }
    }
    set changed {}
    foreach a [get $wt "protein and name CA" {resid resname}] b [get $mut "protein and name CA" {resid resname}] {
        if {$a ne $b} { lappend changed [lindex $a 0] }
    }
    if {$changed ne [list $site]} { error "Attesa la sola sostituzione $name; differenze: $changed." }
    set fittext "protein and chain A and name CA and not resid 37 68 103"
    set a [atomselect $mut $fittext]
    set b [atomselect $wt $fittext]
    set all [atomselect $mut all]
    try {
        if {[$a num] != 115 || [$a get {chain resid name}] ne [$b get {chain resid name}]} {
            error "Corrispondenza CA non valida per $name."
        }
        set data($name,fit) [measure fit $a $b]
        $all move $data($name,fit)
        set data($name,rmsd) [measure rmsd $a $b]
    } finally { $a delete; $b delete; $all delete }
    set neighbors {}
    foreach id [list $wt $mut] {
        set text "protein and chain A and not resid $site and same residue as \
            (protein and chain A and noh and within 5.0 of \
            (protein and chain A and resid $site and noh))"
        set neighbors [concat $neighbors [get $id $text resid]]
    }
    set neighbors [lsort -integer -unique $neighbors]
    set data($name,neighbors) $neighbors
    set data($name,site) $site
    foreach id [list $wt $mut] {
        addrep $id "protein" {NewCartoon 0.28 20.0 4.1 0} {ColorID 6}
        if {[llength $neighbors]} {
            # Side chain + CA: evitare una seconda rete di backbone ciano.
            addrep $id "protein and chain A and noh and resid [join $neighbors { }] and not name N C O OXT OT1 OT2" \
                {Licorice 0.12 20.0 20.0} {ColorID 10}
        }
        set target "protein and chain A and resid $site and noh"
        if {$name ne "H68G"} { append target " and not name N C O OXT OT1 OT2" }
        addrep $id $target {Licorice 0.28 24.0 24.0} {Element}
    }
    set data($name,view) {}
    puts [format "%s: coppia singola pronta, RMSD fit CA %.6f A." $name $data($name,rmsd)]
}

proc ::plainmut::initial_view {name} {
    variable data
    set wt $data($name,WT)
    set keys {center_matrix rotate_matrix scale_matrix global_matrix}
    # Usare la normale vista VMD, senza normalizzazioni o calcoli angolari.
    # resetview puo' agire anche sugli altri modelli: conservarne le matrici.
    set saved {}
    foreach id [molinfo list] {
        if {$id != $wt} { dict set saved $id [molinfo $id get $keys] }
    }
    mol top $wt
    mol on $wt
    try {
        display resetview
        set view [molinfo $wt get $keys]
        set data($name,display_height) [display get height]
    } finally {
        dict for {id matrices} $saved { molinfo $id set $keys $matrices }
    }
    return $view
}
proc ::plainmut::remember {} {
    variable current
    variable data
    if {[llength $current]} {
        lassign $current name state
        set data($name,view) [molinfo $data($name,$state) get \
            {center_matrix rotate_matrix scale_matrix global_matrix}]
        set data($name,display_height) [display get height]
    }
}
proc ::plainmut::show {name state} {
    variable data
    variable order
    variable colors
    variable current
    if {$name ni $order || $state ni {WT MUT}} { error "Uso: mutview K37L|T103L|H68G WT|MUT" }
    rotate stop
    foreach id [molinfo list] { mol off $id }
    if {$data($name,view) eq ""} { set data($name,view) [initial_view $name] }
    foreach model {WT MUT} {
        molinfo $data($name,$model) set {center_matrix rotate_matrix scale_matrix global_matrix} $data($name,view)
    }
    color Element C [dict get $colors $name]
    color Element N blue
    color Element O red
    display projection Orthographic
    display height $data($name,display_height)
    mol top $data($name,$state)
    mol on $data($name,$state)
    set current [list $name $state]
    display update
}
proc mutview {name {state WT}} {
    ::plainmut::remember
    ::plainmut::show [string toupper $name] [string toupper $state]
}
proc ::plainmut::png {path} {
    set ppm "[file rootname $path].ppm"
    render format TachyonInternal PPM
    render aasamples TachyonInternal 12
    render aosamples TachyonInternal 24
    render TachyonInternal $ppm {}
    set image [image create photo -file $ppm -format ppm]
    try {
        set size [list [image width $image] [image height $image]]
        $image write $path -format png
    } finally { image delete $image }
    file delete -- $ppm
    puts "Salvato $path ($size pixel)"
    return $size
}

proc mutrender {} {
    if {!$::plainmut::ready} { error "Caricamento incompleto: non avvio l'export. Invia l'errore di source." }
    ::plainmut::remember
    set stamp [clock format [clock seconds] -format "%Y%m%d_%H%M%S"]
    set base "$::plainmut::folder/run_$stamp"
    set run $base
    for {set i 2} {[file exists $run]} {incr i} { set run "${base}_$i" }
    file mkdir $run
    set notes [open "$run/render_info.txt" w]
    set md [open "$run/INSERT_IN_REPORT.md" w]
    fconfigure $md -encoding utf-8
    try {
        puts $notes "Matched FoldX single mutants. No input files modified."
        puts $notes "VMD [vmdinfo version]; Tk [package provide Tk]"
        puts $md "# Figure blocks: copy into a Markdown file inside report/"
        puts $md ""
        puts $md "Local context is shown in cyan (side chains plus CA), using the same residue set in both panels: the union within 5 A of target heavy atoms in either model. This geometric selection does not establish favorable interactions. The full protein cartoon is gray."
        foreach name $::plainmut::order {
            display update ui
            ::plainmut::show $name WT
            # Congelare la vista per questi due rendering, non la finestra.
            set view $::plainmut::data($name,view)
            set sizes {}
            foreach state {WT MUT} {
                set ::plainmut::data($name,view) $view
                ::plainmut::show $name $state
                lappend sizes [::plainmut::png "$run/${name}_${state}.png"]
                puts $notes "$name $state $::plainmut::data($name,$state,path)"
                puts $notes "element_repairs $::plainmut::data($name,$state,elements)"
            }
            puts $notes "$name camera $view"
            puts $notes "$name display_height $::plainmut::data($name,display_height)"
            puts $notes "$name mutant_alignment $::plainmut::data($name,fit)"
            puts $notes "$name png_pixels $sizes"
            puts $notes "$name fit_CA_RMSD_A $::plainmut::data($name,rmsd)"
            puts $notes "$name neighbors $::plainmut::data($name,neighbors)"
            if {[lindex $sizes 0] ne [lindex $sizes 1]} {
                puts "AVVISO $name: dimensioni WT/MUT diverse. Ripetere mutrender senza ridimensionare durante l'export."
                puts $notes "WARNING: $name pixel dimensions differ; repeat export without resizing."
            }
            puts $md "\n## $name\n"
            puts $md "| Matched WT | Single mutant |"
            puts $md "| :---: | :---: |"
            puts $md "| !\[WT\](../$run/${name}_WT.png) | !\[$name\](../$run/${name}_MUT.png) |"
            set site $::plainmut::data($name,site)
            set carbon [dict get $::plainmut::colors $name]
            puts $md "\n*Matched FoldX BuildModel structures at position $site, aligned and shown with the same camera. Target carbon atoms are $carbon, nitrogen blue and oxygen red. These static models illustrate the substitution, not a demonstrated stabilizing mechanism.*"
        }
        puts $md "\nK37L/T103L show target side chain plus CA. HIS68/GLY68 both show backbone heavy atoms as well, so glycine is not represented by a fictitious side chain. Hydrogen atoms and charges have not been added."
        puts $md "\nThe proposed effects on hydrophobic packing or backbone strain remain hypotheses. Limited exposure requires SASA evidence; a cartoon alone does not measure burial or packing."
    } finally { close $notes; close $md }
    puts "\nSEI PNG SALVATI: $run"
    puts "Blocchi per il report: $run/INSERT_IN_REPORT.md"
}

# Conservare le molecole preesistenti; non imporre alcuna dimensione finestra.
if {!$::plainmut::resume} {
    foreach id [molinfo list] {
        dict set ::plainmut::previous $id [molinfo $id get drawn]
        mol off $id
    }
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
catch {display rendermode GLSL}
if {$::plainmut::resume} {
    foreach name $::plainmut::order { set ::plainmut::data($name,view) {} }
} else {
    foreach name {K37L T103L H68G} r {37 103 68} old {LYS THR HIS} new {LEU LEU GLY} {
        ::plainmut::load_pair $name $r $old $new
    }
}
::plainmut::show K37L WT
set ::plainmut::ready 1
puts "\nPronto: proteina grigia, contesto ciano, target con i colori del report."
puts "K37L: carbonio rosso | T103L: blu | H68G: arancio; N blu e O rosso."
puts "Puoi ruotare/zoomare il WT: mutview conserva la vista per il mutante."
puts "Comandi: mutview K37L WT | mutview K37L MUT | mutrender"
puts "Nessun rendering automatico, nessun controllo bloccante della viewport.\n"
