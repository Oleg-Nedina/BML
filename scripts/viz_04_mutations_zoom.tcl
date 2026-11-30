# ==============================================================================
# viz_04_mutations_zoom.tcl  (Versione Pulita ad Alto Contrasto + Zoom Singoli)
# Confronto strutturale 3D in VMD tra Matched WT e Triplo Mutante
# (K37L in Repeat 1, H68G in Repeat 2, T103L in C-terminal):
#   - Backbone della proteina semi-trasparente (colori Yang et al. 1998) così
#     le 3 mutazioni SALTANO SUBITO ALL'OCCHIO senza essere coperte dal nastro!
#   - Catene laterali WT originali (LYS 37, HIS 68, THR 103) -> ROSSO acceso
#   - Catene laterali MUTATE (LEU 37, GLY 68*, LEU 103)      -> VERDE brillante
#     (*per GLY 68, che non ha catena laterale, aggiunge una sfera VDW sul CA!)
#   - Supporta sia vista globale sia zoom automatico su ciascuna singola mutazione!
#
# Esecuzione dalla cartella BML/:
#   vmd -e scripts/viz_04_mutations_zoom.tcl              (vista globale 3 siti)
#   vmd -e scripts/viz_04_mutations_zoom.tcl -args 37     (zoom su K37L + core Rep1)
#   vmd -e scripts/viz_04_mutations_zoom.tcl -args 68     (zoom su H68G + turn 65-69)
#   vmd -e scripts/viz_04_mutations_zoom.tcl -args 103    (zoom su T103L + C-term)
#
# Oppure nella console VMD scrivi semplicemente: zoom37 | zoom68 | zoom103 | zoomall
# ==============================================================================

color Display Background white
axes location Off
display projection Orthographic
display depthcue off
display rendermode GLSL
display antialias on
display ambientocclusion on

set wt_pdb  "03_mutations/final_models_pdb/2myo_matched_WT_for_K37L_H68G_T103L.pdb"
set mut_pdb "03_mutations/final_models_pdb/2myo_mut_K37L_H68G_T103L.pdb"

# 1. Carica Matched Wild-Type (Mol 0)
set mol_wt [mol new $wt_pdb]
mol rename $mol_wt "WT_Matched_Reference"
mol delrep 0 $mol_wt

# Rep 0 (WT): Catene laterali originali WT (LYS 37, HIS 68, THR 103) in ROSSO acceso
mol representation Licorice 0.24 22.0 22.0
mol color ColorID 1
mol selection "resid 37 68 103 and noh"
mol material AOShiny
mol addrep $mol_wt

# 2. Carica Modello Mutato BuildModel (Mol 1)
set mol_mut [mol new $mut_pdb]
mol rename $mol_mut "Mutant_K37L_H68G_T103L"
mol delrep 0 $mol_mut

# Rep 0..3 (Mut): 4 regioni Yang et al. (1998) in NewCartoon SOTTILE e SEMITRASPARENTE
# cosi' i residui mutati dentro il core si vedono perfettamente!
foreach {r_range cid} {"1 to 27" 0 "28 to 60" 10 "61 to 93" 3 "94 to 118" 7} {
    mol representation NewCartoon 0.22 20.0 3.6 0
    mol color ColorID $cid
    mol selection "protein and resid $r_range"
    mol material Transparent
    mol addrep $mol_mut
}

# Rep 4 (Mut): Catene laterali MUTATE (LEU 37, GLY 68, LEU 103) in VERDE brillante spesso
mol representation Licorice 0.30 22.0 22.0
mol color ColorID 7
mol selection "resid 37 68 103 and noh"
mol material AOShiny
mol addrep $mol_mut

# Rep 5 (Mut): Sfera VDW VERDE sul C-alpha di GLY 68 (la Glicina non ha catena laterale!)
mol representation VDW 0.55 20.0
mol color ColorID 7
mol selection "resid 68 and name CA"
mol material AOShiny
mol addrep $mol_mut

# Rep 6 (Mut): Residui idrofobici vicini del core / tasca (entro 4.2 A dai 3 siti) in Licorice sottile grigio/atomi
mol representation Licorice 0.12 16.0 16.0
mol color ColorID 2
mol selection "(protein and noh and not resid 37 68 103) and within 4.2 of (resid 37 68 103)"
mol material AOChalky
mol addrep $mol_mut
# Spento di default nella vista globale; acceso automaticamente negli zoom 37/68/103!
mol showrep $mol_mut 6 off

# Rep 7 (Mut): Ponte H inter-repeat protetto HIS 40 -> SER 74 (Viola)
mol representation Licorice 0.18 18.0 18.0
mol color ColorID 11
mol selection "resid 40 74 and noh"
mol material AOChalky
mol addrep $mol_mut

# Helper per centrare e zoomare in modo pulito su un singolo sito mutato
proc focus_site {res_id neighbors_sel} {
    global mol_wt mol_mut
    # Mostra solo quel sito specifico in WT (Rosso) e Mutato (Verde)
    mol modselect 0 $mol_wt "resid $res_id and noh"
    mol modselect 4 $mol_mut "resid $res_id and noh"
    if {$res_id == 68} {
        mol showrep $mol_mut 5 on
    } else {
        mol showrep $mol_mut 5 off
    }
    mol modselect 6 $mol_mut "protein and noh and ($neighbors_sel)"
    mol showrep $mol_mut 6 on
    mol showrep $mol_mut 7 off

    # Centra la camera esattamente sul residuo target e fa zoom
    set sel [atomselect $mol_mut "resid $res_id and name CA"]
    set com [measure center $sel]
    $sel delete
    molinfo $mol_mut set center [list $com]
    molinfo $mol_wt  set center [list $com]
    display resetview
    scale by 2.4
    puts ">>> ZOOM ATTIVO SU RESIDUO $res_id (WT = Rosso | Mutato = Verde | Tasca locale = Grigio)"
}

proc zoom37 {} {
    focus_site 37 "resid 35 36 38 40 42 50 51 53 54 67"
    puts "    K37L (Repeat 1): LYS 37 (Rosso) -> LEU 37 (Verde) sigilla il core ILE50/LEU51/PHE53!"
}

proc zoom68 {} {
    focus_site 68 "resid 65 66 67 69 70 71 74"
    puts "    H68G (Repeat 2): HIS 68 (Rosso) -> GLY 68 (Sfera Verde) rilassa il beta-turn 65-69!"
}

proc zoom103 {} {
    focus_site 103 "resid 98 100 101 102 104 105 112 113 115"
    puts "    T103L (C-terminal): THR 103 (Rosso) -> LEU 103 (Verde) riempie la cavita' C-term verso H7!"
}

proc zoomall {} {
    global mol_wt mol_mut
    mol modselect 0 $mol_wt "resid 37 68 103 and noh"
    mol modselect 4 $mol_mut "resid 37 68 103 and noh"
    mol showrep $mol_mut 5 on
    mol showrep $mol_mut 6 off
    mol showrep $mol_mut 7 on
    display resetview
    puts ">>> VISTA GLOBALE ATTIVA: tutti e 3 i siti mutati (37, 68, 103)"
}

# Applica eventuale argomento da riga di comando (-args 37 | 68 | 103)
if {$argc >= 1} {
    set target [lindex $argv 0]
    if {$target eq "37"}  { zoom37 }
    if {$target eq "68"}  { zoom68 }
    if {$target eq "103"} { zoom103 }
} else {
    zoomall
}

puts "\n=========================================================================="
puts " SCENA 3D AD ALTO CONTRASTO CARICATA (Yang et al. 1998)"
puts "   - Cartoon semitrasparente: N-term (Blu), Rep1 (Ciano), Rep2 (Arancio), C-term (Verde)"
puts "   - ROSSO brillante : Catene originali WT (LYS 37, HIS 68, THR 103)"
puts "   - VERDE brillante : Catene mutate (LEU 37, sfera CA GLY 68, LEU 103)"
puts "   - VIOLA           : Ponte H protetto HIS 40 -> SER 74"
puts ""
puts " COMANDI RAPIDI (anche in TkConsole): zoom37 | zoom68 | zoom103 | zoomall"
puts " Salva screenshot in: PRESENTAZIONE/immagini/06_vmd_3d_da_scattare/"
puts "==========================================================================\n"
