#!/bin/sh
# BC (catión de bencetonio, GAFF2 + AM1-BCC) en agua TIP3P con 1 Cl-. Referencia atomística para parametrizar el BC en Martini 3.
# Uso: ./run.sh      (MDRUN_FLAGS="-ntmpi 1 -ntomp 10" por defecto)
set -e
FLAGS="${MDRUN_FLAGS:--ntmpi 1 -ntomp 10}"
gmx grompp -f em.mdp -c bc_agua.gro -p topol.top -o em.tpr -maxwarn 0
gmx mdrun $FLAGS -deffnm em
gmx grompp -f nvt.mdp -c em.gro -p topol.top -o nvt.tpr -maxwarn 0
gmx mdrun $FLAGS -deffnm nvt
gmx grompp -f npt.mdp -c nvt.gro -t nvt.cpt -p topol.top -o npt.tpr -maxwarn 0
gmx mdrun $FLAGS -deffnm npt
gmx grompp -f md.mdp -c npt.gro -t npt.cpt -p topol.top -o md.tpr -maxwarn 0
gmx mdrun $FLAGS -deffnm md
