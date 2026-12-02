# ==============================================================================
# Sei viste locali SEPARATE: matched WT / FoldX single mutant.
# Non modifica viz_04_mutations_zoom.tcl, i PDB o gli input delle simulazioni.
#
# Da BML/, in una NUOVA sessione VMD grafica:
#   source scripts/viz_04_mutations_matched_pairs.tcl
#   ::mutpairs::show K37L WT
#   ::mutpairs::show K37L MUT
#   ::mutpairs::render_all
#
# Fonti e limiti:
# - final_models_pdb/*.pdb: identita', atomi e coordinate effettive.
# - scripts/07_run_foldx_buildmodel.py, righe 129-167: coppie finali BuildModel.
# - viz_01_structure_and_mask.tcl: confini 1-27/28-60/61-93/94-118.
#   La NUOVA palette richiesta e' blu/rosso/verde/viola (0/1/7/11),
#   NON la precedente blu/ciano/arancione/verde. Nessun RGB viene ridefinito.
# - common/charmm36/top_all36_prot.rtf, RESI LYS: stato standard +1.
#   Il segno + e' un'annotazione chimica di questo stato, non una carica
#   atomica letta dai PDB FoldX. Nessun H viene aggiunto.
# - VMD User's Guide: atomselect/mol, measure fit/rmsd, molinfo, graphics,
#   display, material, render, matrici/vettori:
#   https://www.ks.uiuc.edu/Research/vmd/current/ug/node120.html
#   https://www.ks.uiuc.edu/Research/vmd/current/ug/node138.html
#   https://www.ks.uiuc.edu/Research/vmd/current/ug/node142.html
#   https://www.ks.uiuc.edu/Research/vmd/current/ug/node129.html
#   https://www.ks.uiuc.edu/Research/vmd/current/ug/node194.html
# - Tk 8.6 photo: lettura PPM e scrittura PNG nativa, senza ImageMagick:
#   https://www.tcl-lang.org/man/tcl8.6/TkCmd/photo.htm
#
# Il cutoff 4.5 A seleziona il contesto grafico, NON dimostra interazioni.
# Nessuna linea di contatto, H-bond o salt bridge viene disegnata.
# Solo fit rigido in memoria: non vengono salvate nuove coordinate.
# ==============================================================================

if {[llength [molinfo list]] != 0} {
    error "Usare una nuova sessione VMD senza molecole: nessuna scena esistente viene cancellata."
}
if {[namespace exists ::mutpairs]} {
    error "Namespace mutpairs gia' presente: riaprire VMD per ricaricare lo script."
}

namespace eval ::mutpairs {
    variable outdir "PRESENTAZIONE/immagini/regenerated/mutations_matched_pairs"
    variable modeldir "03_mutations/final_models_pdb"
    variable cutoff 4.5
    variable regions {{1 27 0} {28 60 1} {61 93 7} {94 118 11}}
    variable order {K37L H68G T103L}
    variable pair
    variable current {}
    variable viewport
    variable image_size
    # Se una coppia singola manca, usare ENTRAMBI i modelli della coppia tripla.
    # Il fallback viene indicato nei titoli, nei nomi dei file e nel CSV.
    variable allow_triple_fallback 1
    variable specs [dict create \
        K37L [dict create site 37 wt LYS mut LEU forced {50 51 53} \
            spans {(resid 34 to 41) or (resid 49 to 56)} labels {50 51 53}] \
        H68G [dict create site 68 wt HIS mut GLY forced {65 66 67 69} \
            spans {resid 64 to 70} labels {65 67 69}] \
        T103L [dict create site 103 wt THR mut LEU forced {} \
            spans {(resid 100 to 106) or (resid 112 to 117)} labels {}]]
}

proc ::mutpairs::get_atoms {id selection fields} {
    set sel [atomselect $id $selection frame 0]
    try { return [$sel get $fields] } finally { $sel delete }
}

proc ::mutpairs::point {id resid name} {
    set pts [get_atoms $id "protein and chain A and resid $resid and name $name" {x y z}]
    if {[llength $pts] != 1} {
        error "Atomo non univoco/assente: mol $id, A:${resid}:${name}."
    }
    return [lindex $pts 0]
}

proc ::mutpairs::resname {id resid} {
    set names [get_atoms $id "protein and chain A and resid $resid and name CA" resname]
    if {[llength $names] != 1} { error "Residuo A:$resid non univoco/assente." }
    return [lindex $names 0]
}

proc ::mutpairs::csv_row {fp values} {
    set quoted {}
    foreach value $values {
        lappend quoted "\"[string map [list "\"" "\"\""] $value]\""
    }
    puts $fp [join $quoted ,]
}

proc ::mutpairs::validate_model {id} {
    set ca [get_atoms $id "protein and name CA" {chain resid}]
    set expected {}
    for {set r 1} {$r <= 118} {incr r} { lappend expected [list A $r] }
    if {$ca ne $expected} {
        error "Attesi CA univoci e ordinati A:1..118; controllare il PDB di mol $id."
    }
}

proc ::mutpairs::validate_site {id site expected_name} {
    if {[resname $id $site] ne $expected_name} {
        error "Identita' errata in A:$site: atteso $expected_name."
    }
    set required [dict get [dict create \
        LYS {N CA C O CB CG CD CE NZ} LEU {N CA C O CB CG CD1 CD2} \
        HIS {N CA C O CB CG ND1 CD2 CE1 NE2} GLY {N CA C O} \
        THR {N CA C O CB OG1 CG2}] $expected_name]
    set selection "protein and chain A and resid $site and noh"
    set rows [get_atoms $id $selection {name element}]
    set names {}
    foreach row $rows {
        lappend names [lindex $row 0]
    }
    if {[lsort $names] ne [lsort $required]} {
        error "Atomi pesanti mancanti/duplicati/inattesi in $expected_name$site: $names."
    }
    # FoldX omette le colonne elemento: VMD 2 puo' importare questi atomi come X.
    # Dopo la verifica ESATTA del residuo e del suo insieme di atomi, la
    # nomenclatura standard distingue senza ambiguita' C/N/O (CA = C-alfa,
    # non calcio). Non applicare euristiche generiche ad atomi sconosciuti.
    set standard_elements [dict create \
        N N CA C C C O O CB C CG C CD C CE C NZ N \
        CD1 C CD2 C ND1 N CE1 C NE2 N OG1 O CG2 C]
    set elements {}
    set repairs {}
    foreach row $rows {
        lassign $row name element
        set expected_element [dict get $standard_elements $name]
        if {$element ne $expected_element} {
            # Riparare soltanto un dato mancante, mai un elemento noto in conflitto.
            if {$element ni {X {}}} {
                error "Elemento noto in conflitto: $expected_name$site/$name = $element, atteso $expected_element."
            }
            lappend repairs [list $name $element $expected_element]
        }
        lappend elements $expected_element
    }
    if {[llength $repairs]} {
        set sel [atomselect $id $selection frame 0]
        try {
            set coordinates_before [$sel get {x y z}]
            $sel set element $elements
            if {[$sel get element] ne $elements || \
                    [$sel get {x y z}] ne $coordinates_before} {
                error "Verifica dell'assegnazione elementi fallita per $expected_name$site."
            }
        } finally { $sel delete }
        puts "INFO mol $id, $expected_name$site: [llength $repairs] elementi mancanti assegnati in memoria da nomi atomici verificati; coordinate invariate."
    }
    return $repairs
}

# Distanza minima reale; NON attribuisce natura/favorevolezza a un'interazione.
# Restituisce distanza, nome atomo target, nome atomo del residuo di contesto.
proc ::mutpairs::minimum_distance {id site other {sidechains 0}} {
    set extra ""
    if {$sidechains} { set extra "and not name N CA C O OXT OT1 OT2" }
    set a [get_atoms $id "protein and chain A and resid $site and noh $extra" {name x y z}]
    set b [get_atoms $id "protein and chain A and resid $other and noh $extra" {name x y z}]
    if {![llength $a] || ![llength $b]} { return {NA NA NA} }
    set minimum Inf
    set closest {}
    foreach aa $a {
        foreach bb $b {
            set distance [veclength [vecsub [lrange $aa 1 3] [lrange $bb 1 3]]]
            if {$distance < $minimum} {
                set minimum $distance
                set closest [list $minimum [lindex $aa 0] [lindex $bb 0]]
            }
        }
    }
    return $closest
}

proc ::mutpairs::add_rep {id selection representation coloring material_name} {
    mol representation {*}$representation
    mol color {*}$coloring
    mol selection $selection
    mol material $material_name
    mol addrep $id
}

proc ::mutpairs::build_pair {name} {
    variable modeldir
    variable specs
    variable pair
    variable cutoff
    variable regions
    variable allow_triple_fallback
    set spec [dict get $specs $name]
    set site [dict get $spec site]
    set tag $name
    set kind single
    set wt_path "$modeldir/2myo_matched_WT_for_${tag}.pdb"
    set mut_path "$modeldir/2myo_mut_${tag}.pdb"
    if {![file isfile $wt_path] || ![file isfile $mut_path]} {
        if {!$allow_triple_fallback} { error "Coppia singola $name incompleta." }
        set tag K37L_H68G_T103L
        set kind triple_fallback
        set wt_path "$modeldir/2myo_matched_WT_for_${tag}.pdb"
        set mut_path "$modeldir/2myo_mut_${tag}.pdb"
        puts "ATTENZIONE $name: fallback ESPLICITO alla coppia WT/triplo $tag."
    }
    foreach state {WT MUT} path [list $wt_path $mut_path] {
        if {![file isfile $path]} { error "File necessario assente: $path" }
        set id [mol new $path type pdb waitfor all]
        mol rename $id "${name}_${state}_${kind}"
        mol delrep 0 $id
        mol off $id
        validate_model $id
        set pair($name,$state) $id
        set pair($name,$state,path) $path
    }
    set wt $pair($name,WT)
    set mut $pair($name,MUT)
    set pair($name,kind) $kind
    set pair($name,site) $site
    set pair($name,WT,element_repairs) [validate_site $wt $site [dict get $spec wt]]
    set pair($name,MUT,element_repairs) [validate_site $mut $site [dict get $spec mut]]

    # Verifica l'intera sequenza, non soltanto il sito da fotografare.
    set changed {}
    for {set r 1} {$r <= 118} {incr r} {
        if {[resname $wt $r] ne [resname $mut $r]} { lappend changed $r }
    }
    set expected_changes [list $site]
    if {$kind eq "triple_fallback"} { set expected_changes {37 68 103} }
    if {$changed ne $expected_changes} {
        error "$name: differenze di sequenza $changed, attese $expected_changes."
    }
    foreach r {37 68 103} old {LYS HIS THR} new {LEU GLY LEU} {
        if {[resname $wt $r] ne $old} { error "$name: riferimento WT inatteso a $r." }
        if {[lsearch -exact $changed $r] >= 0 && [resname $mut $r] ne $new} {
            error "$name: sostituzione inattesa a $r."
        }
    }

    # Fit globale su CA omologhi, escludendo tutti e tre i siti di progetto.
    # La corrispondenza ordinata e' gia' verificata da validate_model.
    set fit_selection "protein and chain A and name CA and not resid 37 68 103"
    set a [atomselect $mut $fit_selection]
    set b [atomselect $wt $fit_selection]
    set all [atomselect $mut all]
    try {
        set pair($name,fit_matrix) [measure fit $a $b]
        $all move $pair($name,fit_matrix)
        set pair($name,fit_rmsd) [measure rmsd $a $b]
    } finally { $a delete; $b delete; $all delete }

    # Medesimo insieme di residui di contesto: unione WT/MUT, non due
    # selezioni diverse che potrebbero suggerire scomparsa/apparsa di residui.
    set context [dict get $spec forced]
    foreach id [list $wt $mut] {
        set near "protein and chain A and not resid $site and same residue as \
            (protein and chain A and noh and within $cutoff of \
            (protein and chain A and resid $site and noh))"
        set context [concat $context [get_atoms $id $near resid]]
    }
    set context [lsort -integer -unique $context]
    set pair($name,context) $context
    foreach r {50 51 53} expected {ILE LEU PHE} {
        if {$name eq "K37L" && \
                ([resname $wt $r] ne $expected || [resname $mut $r] ne $expected)} {
            error "Identita' del contesto K37L inattesa a $r: atteso $expected."
        }
    }
    set labels [dict get $spec labels]
    if {$name eq "T103L"} {
        # Principali residui di contesto non adiacenti in sequenza, ordinati
        # per distanza minima osservata in almeno uno dei due modelli.
        set ranked {}
        foreach r $context {
            if {abs($r - $site) <= 1} { continue }
            set dw [lindex [minimum_distance $wt $site $r] 0]
            set dm [lindex [minimum_distance $mut $site $r] 0]
            lappend ranked [list [expr {min($dw, $dm)}] $r]
        }
        foreach item [lrange [lsort -real -index 0 $ranked] 0 2] {
            lappend labels [lindex $item 1]
        }
    }
    set pair($name,labels) $labels
    set spans [dict get $spec spans]
    set pair($name,visible_selection) \
        "protein and chain A and noh and ((resid $site [join $context { }]) or \
        (($spans) and name N CA C O))"
    foreach id [list $wt $mut] {
        foreach region $regions {
            lassign $region first last cid
            add_rep $id "protein and chain A and ($spans) and resid $first to $last" \
                {NewCartoon 0.18 20.0 3.2 0} [list ColorID $cid] MutationPairCartoon
        }
        if {[llength $context]} {
            add_rep $id "protein and chain A and noh and resid [join $context { }]" \
                {Licorice 0.10 18.0 18.0} {ColorID 2} AOChalky
        }
        add_rep $id "protein and chain A and resid $site and noh" \
            {Licorice 0.26 24.0 24.0} {Element} AOShiny
    }
    make_view $name
    puts [format "%s: %s, fit CA RMSD = %.6f A; contesto condiviso: %s" \
        $name $kind $pair($name,fit_rmsd) $context]
}

# Camera derivata SOLO dal WT e poi condivisa. HIS68 e' visto di faccia
# rispetto al suo anello; K37/T103 mostrano la direzione del gruppo terminale.
proc ::mutpairs::make_view {name} {
    variable pair
    variable viewport
    set wt $pair($name,WT)
    set site $pair($name,site)
    set ca [point $wt $site CA]
    switch $name {
        K37L {
            set x [vecnorm [vecsub [point $wt 37 NZ] $ca]]
            set helper [vecsub [point $wt 50 CA] $ca]
        }
        H68G {
            set cg [point $wt 68 CG]
            set x [vecnorm [vecsub [point $wt 68 ND1] $cg]]
            set helper [vecsub [point $wt 68 CD2] $cg]
        }
        T103L {
            set x [vecnorm [vecsub [point $wt 103 OG1] [point $wt 103 CB]]]
            set helper [vecsub [point $wt 103 C] $ca]
        }
    }
    set cross [veccross $x $helper]
    if {[veclength $cross] < 1.0e-6} { error "$name: riferimenti camera collineari." }
    set z [vecnorm $cross]
    set y [vecnorm [veccross $z $x]]
    set rotation [list [concat $x 0.0] [concat $y 0.0] [concat $z 0.0] {0 0 0 1}]
    set pair($name,axes) [list $x $y $z]
    set coords {}
    foreach state {WT MUT} {
        set coords [concat $coords [get_atoms $pair($name,$state) \
            $pair($name,visible_selection) {x y z}]]
    }
    set lo {Inf Inf Inf}
    set hi {-Inf -Inf -Inf}
    foreach p $coords {
        set q [list [vecdot $x $p] [vecdot $y $p] [vecdot $z $p]]
        for {set i 0} {$i < 3} {incr i} {
            lset lo $i [expr {min([lindex $lo $i], [lindex $q $i])}]
            lset hi $i [expr {max([lindex $hi $i], [lindex $q $i])}]
        }
    }
    set mid [vecscale 0.5 [vecadd $lo $hi]]
    set center [vecadd [vecscale [lindex $mid 0] $x] \
        [vecscale [lindex $mid 1] $y] [vecscale [lindex $mid 2] $z]]
    set extent [vecsub $hi $lo]
    set aspect [expr {double([lindex $viewport 0]) / [lindex $viewport 1]}]
    # Margine per etichette e titoli; dimensioni molecolari misurate, non ipotizzate.
    set height [expr {max([lindex $extent 1] + 8.0, \
        ([lindex $extent 0] + 12.0) / $aspect)}]
    set s [expr {1.65 / $height}]
    set scaling [list [list $s 0 0 0] [list 0 $s 0 0] [list 0 0 $s 0] {0 0 0 1}]
    set pair($name,view) [list [transoffset [vecscale -1 $center]] \
        $rotation $scaling [transidentity]]
    set pair($name,center) $center
    set pair($name,world_height) [expr {2.0 / $s}]
    annotate $name
}

# Coordinate grafiche nel piano della vista. Non muovono gli atomi.
proc ::mutpairs::offset {name point dx dy} {
    variable pair
    lassign $pair($name,axes) x y z
    return [vecadd $point [vecscale $dx $x] [vecscale $dy $y]]
}

proc ::mutpairs::annotate {name} {
    variable pair
    variable viewport
    set site $pair($name,site)
    set wt $pair($name,WT)
    set ca [point $wt $site CA]
    set h $pair($name,world_height)
    set w [expr {$h * [lindex $viewport 0] / double([lindex $viewport 1])}]
    set title_position [offset $name $pair($name,center) [expr {-$w * 0.45}] [expr {$h * 0.43}]]
    set used {}
    set label_positions {}
    foreach r $pair($name,labels) {
        set anchor [point $wt $r CA]
        set dx 0.7
        set dy 1.0
        # Piccola separazione verticale dei label vicini, identica nella coppia.
        set p [offset $name $anchor $dx $dy]
        lassign $pair($name,axes) x y z
        foreach previous $used {
            if {abs([vecdot $x [vecsub $p $previous]]) < 4.0 && \
                    abs([vecdot $y [vecsub $p $previous]]) < 1.4} {
                set dy [expr {$dy + 1.6}]
                set p [offset $name $anchor $dx $dy]
            }
        }
        lappend used $p
        dict set label_positions $r $p
    }
    foreach state {WT MUT} {
        set id $pair($name,$state)
        graphics $id delete all
        graphics $id materials off
        graphics $id color black
        set model_label "mutante singolo"
        if {$state eq "WT"} { set model_label "WT matched" }
        if {$pair($name,kind) eq "triple_fallback"} {
            append model_label " | COPPIA TRIPLO (fallback)"
        }
        set target_name "[resname $id $site]$site"
        graphics $id text $title_position "$name | $model_label | $target_name" size 1.05 thickness 1.5
        graphics $id text [offset $name $ca 0.8 -1.6] $target_name size 1.05 thickness 1.5
        foreach r $pair($name,labels) {
            graphics $id text [dict get $label_positions $r] \
                "[resname $id $r]$r" size 0.85 thickness 1.2
        }
        if {$state eq "WT"} {
            if {$name eq "K37L"} {
                graphics $id text [offset $name [point $id 37 NZ] 0.5 0.7] \
                    "NZ: ammina + (CHARMM)" size 0.8 thickness 1.2
            } elseif {$name eq "T103L"} {
                graphics $id text [offset $name [point $id 103 OG1] 0.5 0.7] \
                    "OG1 (OH)" size 0.8 thickness 1.2
            }
        } elseif {$name eq "H68G"} {
            graphics $id text [offset $name $ca 0.8 -3.1] \
                "nessun CB / nessun anello" size 0.85 thickness 1.2
        }
    }
}

proc ::mutpairs::show {name state} {
    variable pair
    variable order
    variable current
    variable viewport
    if {$name ni $order || $state ni {WT MUT}} { error "Uso: ::mutpairs::show K37L|H68G|T103L WT|MUT" }
    if {[display get size] ne $viewport} {
        error "Finestra ridimensionata: ripristinare 'display resize $viewport' prima di confrontare le viste."
    }
    set owned {}
    foreach item $order {
        foreach model {WT MUT} { lappend owned $pair($item,$model) }
    }
    if {[lsort -integer [molinfo list]] ne [lsort -integer $owned]} {
        error "Molecole aggiunte/rimosse dalla sessione: confronto bloccato per evitare scene contaminate."
    }
    rotate stop
    foreach item $order {
        foreach model {WT MUT} { mol off $pair($item,$model) }
    }
    # Non usare resetview: le quattro matrici sono le STESSE per entrambi.
    foreach model {WT MUT} {
        molinfo $pair($name,$model) set \
            {center_matrix rotate_matrix scale_matrix global_matrix} $pair($name,view)
    }
    if {[molinfo $pair($name,WT) get {center_matrix rotate_matrix scale_matrix global_matrix}] ne \
            [molinfo $pair($name,MUT) get {center_matrix rotate_matrix scale_matrix global_matrix}]} {
        error "$name: matrici WT/MUT non identiche."
    }
    mol top $pair($name,$state)
    mol on $pair($name,$state)
    set current [list $name $state]
    display update
}

# Dopo un'eventuale rotazione/zoom manuale, memorizza la vista e copiala
# ESATTAMENTE all'altro stato. Le annotazioni restano legate alla scena.
proc ::mutpairs::save_view {} {
    variable current
    variable pair
    if {![llength $current]} { error "Nessuna vista attiva." }
    rotate stop
    lassign $current name state
    set pair($name,view) [molinfo $pair($name,$state) get \
        {center_matrix rotate_matrix scale_matrix global_matrix}]
    show $name $state
    puts "Camera $name memorizzata e condivisa con WT/MUT."
}

proc ::mutpairs::write_qc {} {
    variable outdir
    variable order
    variable pair
    variable cutoff
    set provenance [open "$outdir/model_provenance.csv" {WRONLY CREAT EXCL}]
    set environment [open "$outdir/local_environment.csv" {WRONLY CREAT EXCL}]
    try {
        csv_row $provenance {mutation state kind input_pdb target_residue element_repairs fit_CA_RMSD_A context_resids}
        csv_row $environment {mutation state context_residue min_heavy_A target_atom context_atom min_sidechain_A sidechain_target_atom sidechain_context_atom within_graphical_cutoff}
        foreach name $order {
            set site $pair($name,site)
            foreach state {WT MUT} {
                set id $pair($name,$state)
                csv_row $provenance [list $name $state $pair($name,kind) \
                    $pair($name,$state,path) "[resname $id $site]$site" \
                    $pair($name,$state,element_repairs) \
                    $pair($name,fit_rmsd) $pair($name,context)]
                foreach r $pair($name,context) {
                    set d [minimum_distance $id $site $r]
                    set sc [minimum_distance $id $site $r 1]
                    set near [expr {[lindex $d 0] <= $cutoff}]
                    csv_row $environment [concat [list $name $state "[resname $id $r]$r"] $d $sc [list $near]]
                    if {$name eq "K37L" && $r in {50 51 53}} {
                        puts [format "  K37L %s -> %s%d: d_min heavy %.3f A, atomi %s/%s; entro %.1f A: %s" \
                            $state [resname $id $r] $r [lindex $d 0] \
                            [lindex $d 1] [lindex $d 2] $cutoff $near]
                        if {!$near} {
                            puts "    NON vicino entro il cutoff grafico: mostrato solo come contesto richiesto."
                        }
                    }
                }
            }
        }
    } finally { close $provenance; close $environment }
}

proc ::mutpairs::filestem {name state} {
    variable pair
    if {$state eq "WT"} { set suffix WT_matched } else { set suffix MUT_single }
    if {$pair($name,kind) eq "triple_fallback"} { append suffix _TRIPLE_FALLBACK }
    return "${name}_${suffix}"
}

proc ::mutpairs::preflight {names} {
    variable outdir
    foreach name $names {
        foreach state {WT MUT} {
            set stem [filestem $name $state]
            foreach path [list "$outdir/$stem.png" "$outdir/_render_intermediate/$stem.ppm"] {
                if {[file exists $path]} { error "Non sovrascrivo il file esistente: $path" }
            }
        }
        if {[file exists "$outdir/${name}_camera.dat"]} {
            error "Camera gia' esportata per $name: usare una nuova cartella per una nuova versione."
        }
    }
}

proc ::mutpairs::render_pair {name} {
    variable order
    variable pair
    variable outdir
    variable viewport
    variable image_size
    if {$name ni $order} { error "Mutazione non riconosciuta: $name" }
    preflight [list $name]
    set dimensions {}
    foreach state {WT MUT} {
        show $name $state
        set stem [filestem $name $state]
        set ppm "$outdir/_render_intermediate/$stem.ppm"
        set png "$outdir/$stem.png"
        puts "Render $name $state: $png"
        # Motore incorporato: nessun comando esterno, nessun 'magick'.
        render TachyonInternal $ppm {}
        if {![file isfile $ppm] || [file size $ppm] == 0} {
            error "TachyonInternal non ha prodotto il PPM: $ppm"
        }
        set photo [image create photo -file $ppm -format ppm]
        try {
            set size [list [image width $photo] [image height $photo]]
            if {[llength $dimensions] && $size ne $dimensions} {
                error "$name: risoluzioni WT/MUT diverse ($dimensions / $size)."
            }
            set dimensions $size
            $photo write $png -format png
        } finally { image delete $photo }
        # Rimuove SOLO l'intermedio appena creato, dopo il successo della conversione.
        file delete -- $ppm
        puts "  PNG effettivo: $size pixel."
    }
    set fp [open "$outdir/${name}_camera.dat" {WRONLY CREAT EXCL}]
    try {
        puts $fp "# Stesse matrici WT/MUT; fit rigido del mutante prima della vista."
        puts $fp "projection [display get projection]"
        puts $fp "display_height [display get height]"
        puts $fp "viewport $viewport"
        puts $fp "png_pixels $dimensions"
        puts $fp "kind $pair($name,kind)"
        puts $fp "fit_matrix $pair($name,fit_matrix)"
        puts $fp "view_matrices $pair($name,view)"
    } finally { close $fp }
}

proc ::mutpairs::render_all {} {
    variable order
    preflight $order
    foreach name $order { render_pair $name }
    puts "Sei PNG separati esportati. Controllare etichette, inquadratura e fedelta' prima delle slide."
}

# --- Inizializzazione: solo quando L'UTENTE esegue questo script in VMD. ---
package require Tk 8.6
if {[lsearch -exact [render list] TachyonInternal] < 0 || \
        [lsearch -exact [render formats TachyonInternal] PPM] < 0} {
    error "Necessario TachyonInternal con output PPM; inviare 'render list' e 'render formats TachyonInternal'."
}
# Verifica in memoria il supporto PNG prima di avviare rendering costosi.
set ::mutpairs::probe [image create photo -width 1 -height 1]
try {
    $::mutpairs::probe data -format png
} finally {
    image delete $::mutpairs::probe
    unset ::mutpairs::probe
}
foreach path {model_provenance.csv local_environment.csv} {
    if {[file exists "$::mutpairs::outdir/$path"]} {
        error "Output gia' presenti: $::mutpairs::outdir/$path. Per una nuova versione cambiare outdir."
    }
}
file mkdir "$::mutpairs::outdir/_render_intermediate"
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
# I colori di regione non sono alterati: si configura solo la categoria Element.
color Element C tan
color Element N blue
color Element O red
color Element H white
color Element S yellow
material add MutationPairCartoon
material change opacity MutationPairCartoon 0.25
material change specular MutationPairCartoon 0.0
display resize 1200 900
display update ui
set ::mutpairs::viewport [display get size]
render format TachyonInternal PPM
render aasamples TachyonInternal 12
render aosamples TachyonInternal 24
# Alcune versioni espongono imagesize, altre seguono la finestra. Capability
# probe: se non supportato, nessuna promessa di una risoluzione inesistente.
set ::mutpairs::image_size [list 2400 [expr {round(2400.0 * \
    [lindex $::mutpairs::viewport 1] / [lindex $::mutpairs::viewport 0])}]]
if {[catch {render imagesize TachyonInternal {*}$::mutpairs::image_size}]} {
    puts "NOTA: imagesize non disponibile; render alla risoluzione della finestra $::mutpairs::viewport."
}
foreach name $::mutpairs::order { ::mutpairs::build_pair $name }
::mutpairs::write_qc
::mutpairs::show K37L WT
puts "\nViste matched pronte; nessun PNG salvato automaticamente."
puts "Palette regionale: 1-27 blu, 28-60 rosso, 61-93 verde, 94-118 viola."
puts "Target: C tan, N blu, O rosso; contesto grigio sottile."
puts "H non aggiunti: OG1 indica il gruppo OH, GLY68 mostra solo gli atomi presenti."
puts "Distanze nel CSV = geometria statica, NON prova di stabilizzazione o H-bond."
puts "Comandi: ::mutpairs::show K37L WT | ::mutpairs::show K37L MUT"
puts "         ::mutpairs::save_view  (dopo rotazione/zoom manuali)"
puts "         ::mutpairs::render_pair K37L | ::mutpairs::render_all"
puts "Output: $::mutpairs::outdir\n"
