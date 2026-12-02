# ==============================================================================
# viz_02_solvated_box.tcl
# Script grafico VMD per generare la Figura della Scatola d'Acqua (Fase 1 - Slide 3):
#   - Carica il sistema solvatato e ionizzato (2myo_wb_ionized.psf / .pdb)
#   - Sfondo bianco, proiezione ortografica, senza assi
#   - Proteina: le stesse quattro regioni/colori/materiali di viz_01
#   - Ioni Na+ viola e Cl- gialli come sfere (VDW), senza sottocampionamento
#   - Acqua azzurro-grigio molto chiaro, Lines con opacita' 0.10; bordo PBC nero
#   - Solo visualizzazione: nessun wrap, spostamento o salvataggio di coordinate
#
# Esecuzione dalla cartella principale BML/:
#   vmd -e scripts/viz_02_solvated_box.tcl
#
# Fonti:
#   scripts/viz_01_structure_and_mask.tcl: confini, NewCartoon e AOChalky.
#   04_md_simulations/WT/wt_400K_seed1.conf: cella iniziale e cellOrigin.
#   VMD Tcl Text Commands: mol/atomselect (caricamento/QC), rotate/scale (vista):
#   https://www.ks.uiuc.edu/Research/vmd/current/ug/node120.html
#   VMD User's Guide, NewCartoon; color/colorinfo; material; display; render:
#   https://www.ks.uiuc.edu/Research/vmd/current/ug/node70.html
#   https://www.ks.uiuc.edu/Research/vmd/current/ug/node83.html
#   https://www.ks.uiuc.edu/Research/vmd/current/ug/node124.html
#   https://www.ks.uiuc.edu/Research/vmd/current/ug/node136.html
#   https://www.ks.uiuc.edu/Research/vmd/current/ug/node126.html
#   https://www.ks.uiuc.edu/Research/vmd/current/ug/node147.html
#   PBCTools, sezioni 3 e 9: https://www.ks.uiuc.edu/Research/vmd/plugins/pbctools/
#   Comandi di rendering e QC: README_SCREENSHOT_VMD.md nella cartella immagini.
# ==============================================================================

set solvated_box_molid [mol new 01_structures/2myo_wb_ionized.psf type psf waitfor all]
mol addfile 01_structures/2myo_wb_ionized.pdb type pdb waitfor all molid $solvated_box_molid

# QC in sola lettura: tutte le particelle devono restare presenti nella scena.
# Conteggi verificati nel PSF; TIP3P ha un ossigeno OH2 per molecola.
foreach {label selection expected} {
    SOD   {resname SOD}        23
    CLA   {resname CLA}        18
    TIP3P {water and name OH2} 6535
} {
    set box_sel [atomselect $solvated_box_molid $selection]
    set box_count [$box_sel num]
    $box_sel delete
    if {$box_count != $expected} {
        error "QC box WT: $label = $box_count, attesi $expected. Rendering interrotto."
    }
}

color Display Background white
display backgroundgradient off
axes location Off
display projection Orthographic
display depthcue off
display antialias on
display ambientocclusion on
# GLSL abilita la trasparenza alpha nel display interattivo, se disponibile.
# Per AO e trasparenza finale usare Tachyon, non Snapshot.
if {[catch {display rendermode GLSL} box_glsl_error]} {
    puts "AVVISO: GLSL non disponibile ($box_glsl_error); verificare il render Tachyon."
}

mol delrep 0 $solvated_box_molid

# 1. Proteina: quattro rep, con identici spessore, risoluzione e spline.
# Non estendere/sovrapporre le selezioni ai confini tra regioni.
# N-terminal (1-27): Blu, ColorID 0.
mol representation NewCartoon 0.30 20.0 4.1 0
mol color ColorID 0
mol selection "protein and resid 1 to 27"
mol material AOChalky
mol addrep $solvated_box_molid

# Ankyrin Repeat 1 (28-60): Ciano, ColorID 10.
mol representation NewCartoon 0.30 20.0 4.1 0
mol color ColorID 10
mol selection "protein and resid 28 to 60"
mol material AOChalky
mol addrep $solvated_box_molid

# Ankyrin Repeat 2 (61-93): Arancione, ColorID 3.
mol representation NewCartoon 0.30 20.0 4.1 0
mol color ColorID 3
mol selection "protein and resid 61 to 93"
mol material AOChalky
mol addrep $solvated_box_molid

# C-terminal (94-118): Verde, ColorID 7.
mol representation NewCartoon 0.30 20.0 4.1 0
mol color ColorID 7
mol selection "protein and resid 94 to 118"
mol material AOChalky
mol addrep $solvated_box_molid

# 2. Tutti i 23 Na+ (SOD): Viola, ColorID 11.
# ID 11 = purple e ID 4 = yellow: tabella ufficiale VMD, "Coloring Methods".
mol representation VDW 0.8 20.0
mol color ColorID 11
mol selection "resname SOD"
mol material AOEdgy
mol addrep $solvated_box_molid

# 3. Tutti i 18 Cl- (CLA): Giallo, ColorID 4.
mol representation VDW 0.8 20.0
mol color ColorID 4
mol selection "resname CLA"
mol material AOEdgy
mol addrep $solvated_box_molid

# 4. Tutte le acque TIP3P: Lines sottili, azzurro-grigio molto chiaro.
# Riserviamo solo ID 32 (base color orange3), non usato dalle altre rep.
# Nessuna ridefinizione dei ColorID proteici 0/10/3/7 o dei materiali di viz_01.
# RGB e opacita' sono scelte grafiche, non parametri fisici del solvente.
color change rgb 32 0.78 0.85 0.90
material add SolvatedBoxWater
material change opacity SolvatedBoxWater 0.10
material change specular SolvatedBoxWater 0.0
mol representation Lines 1.0
mol color ColorID 32
mol selection "water"
mol material SolvatedBoxWater
mol addrep $solvated_box_molid

# 5. Cella INIZIALE WT: dimensioni e centro dai .conf, non dal CRYST1 del PDB.
# Il CRYST1 e pbc_box_params.txt hanno piccole differenze rispetto ai .conf.
# Impostiamo solo metadati VMD e bordo grafico; PSF/PDB restano intatti.
package require pbctools
pbc set {71.840 58.972 54.840} -molid $solvated_box_molid -all
pbc box -molid $solvated_box_molid -center origin -shiftcenter {7.735 -8.087 86.003} -color black -material Opaque -width 2.0

# 6. Vista obliqua ortografica: rotazioni/scalatura della scena, non degli atomi.
# Manteniamo un margine attorno al box per non tagliare vertici e ioni.
display resize 1000 750
display resetview
rotate x by -20
rotate y by -25
rotate z by 10
scale by 0.78
display update ui

set solvated_box_output "PRESENTAZIONE/immagini/06_vmd_3d_da_scattare/box_periodico_solvato_TIP3P_Ioni_consistent"
puts "\n=================================================================="
puts "  SCENA 3D DELLA SCATOLA D'ACQUA PRONTA PER LA FOTO (Slide 3)!"
puts "  - N-terminal        1-27:  Blu       (ColorID 0)"
puts "  - Ankyrin Repeat 1  28-60: Ciano     (ColorID 10)"
puts "  - Ankyrin Repeat 2  61-93: Arancione (ColorID 3)"
puts "  - C-terminal       94-118: Verde     (ColorID 7)"
puts "  - Proteina: NewCartoon 0.30 20.0 4.1 0, materiale AOChalky"
puts "  - Sfere Viola (23):  Ioni Sodio Na+  (ColorID 11, AOEdgy)"
puts "  - Sfere Gialle (18): Ioni Cloro Cl-  (ColorID 4, AOEdgy)"
puts "  - 6535 acque TIP3P: Lines 1.0 azzurro-grigio chiaro (ID 32)"
puts "    RGB 0.78/0.85/0.90; opacita' 0.10 (90% trasparenza)"
puts "  - Bordo PBC nero: 71.840 x 58.972 x 54.840 A"
puts "    Centro come nei .conf WT: 7.735, -8.087, 86.003 A"
puts ""
puts "  Nessuna immagine salvata automaticamente; figura originale preservata."
puts "  Output PNG: ${solvated_box_output}.png"
puts ""
puts "  Render HQ 3200 x 2400 dalla Tk Console (Tachyon + ImageMagick 7):"
puts {  render format Tachyon TGA}
puts {  render aasamples Tachyon 12}
puts {  render aosamples Tachyon 24}
puts {  render Tachyon "${solvated_box_output}.dat" "[render options Tachyon] -res 3200 2400"}
puts {  exec magick "${solvated_box_output}.dat.tga" "${solvated_box_output}.png"}
puts "  Dettagli/fallback: README_SCREENSHOT_VMD.md nella cartella immagini."
puts "==================================================================\n"
