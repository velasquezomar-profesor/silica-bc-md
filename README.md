# silica-bc-md: piloto CG (Martini 3) siguiendo a Stavert et al.

Etapa S0a: validación del flujo con CTAB. Objetivo (Stavert, Mol. Simul. 51 (2025) 188): número de agregación medio ≈ 125 a 3 % p/p y ≈ 167 a 6 % p/p.

## Uso

    ./scripts/get_martini3.sh
    ./scripts/make_S0a.sh
    cd S0a/ctab_6wt_r1 && ./run.sh

`get_martini3.sh` descarga los 3 archivos de Martini 3.0.0 (16 MB, commit fijado y verificado con sha256; no se versionan). `make_S0a.sh` regenera los `conf.gro` (no se versionan; son deterministas con la semilla). Para réplicas, añadir semillas en el bucle del script.

`run.sh` corre minimización, NVT (2 fs), NPT (2 fs, c-rescale) y producción (30 fs).

## Del artículo (Tablas 1-2 y métodos)

- CTA⁺: cabeza H1 = Q2, cola T2–T5 = C1. Enlaces H1–T2 0.375 nm/39 000; T2–T3 y T3–T4 0.478/3450. Ángulos H1–T2–T3 156°/180; T2–T3–T4 y T3–T4–T5 150°/100.
- Producción: dt 30 fs, leap-frog, v-rescale, Parrinello-Rahman, corte Verlet 1.1 nm, reaction-field con εr = 15.
- Equilibración: minimización steepest-descent, NVT con v-rescale a 2 fs, NpT a 2 fs.

## Supuestos míos (no vienen en el texto leído; revisar)

1. Enlace T4–T5 = 0.483 nm / 3450: la Tabla 1 extraída del PDF dice "T3–T5", que probablemente es una errata (cadena lineal).
2. Ángulos con funct 2 (coseno armónico), el estándar de Martini.
3. Bromuro: bead `SQ4` del archivo de iones de Martini 3 (`martini_v3.0.0_ions_v1.itp`). El artículo no indica qué modelo usa.
4. Sin bead anticongelante (en Martini 3 no se usa por defecto).
5. Temperatura 298 K. El artículo da 298 K para los atomísticos; la del CG no aparece en el texto leído.
6. Duraciones de equilibración (NVT 100 ps, NPT 200 ps) y barostato de equilibración C-rescale (el Mol. Simul. dice Berendsen; el RSC dice C-rescale).
7. Configuración inicial: retícula cúbica con cadenas de CTAB colocadas al azar sobre ejes de la retícula; la minimización la relaja. Si el empaquetado produce solapes, cambiar de semilla.
8. "% p/p" = masa de CTAB (364.45 g/mol, con Br) sobre masa total, con un bead W = 4 H₂O (72.06 g/mol). El artículo no define la base exacta.

## Análisis: número de agregación

    python3 -m pip install MDAnalysis scipy
    python3 scripts/agregacion.py --top S0a/ctab_6wt_r1/npt.gro --traj S0a/ctab_6wt_r1/md.xtc --begin 200 --out agg_6wt.csv
    python3 scripts/agregacion.py --top S0a/ctab_3wt_r1/npt.gro --traj S0a/ctab_3wt_r1/md.xtc --begin 200 --out agg_3wt.csv --sweep

Dos moléculas están en el mismo agregado si alguna pareja de cuentas de cola (T2-T5) está a ≤ 0.76 nm (criterio de Pérez-Sánchez 2016, Martini 2.2), con condiciones periódicas; los agregados son las componentes conexas. Reporta Nn (numérica), Nw (en peso), las mismas solo para agregados ≥ 10 (`--min-micela`) y la fracción libre, con error por bloques. `--sweep` repite con cortes de 0.6 a 1.0 nm para ver la sensibilidad.

Límites: el corte de 0.76 nm viene de Martini 2.2 y no se verificó en Stavert (Martini 3); el artículo no dice si su 125/167 es Nn o Nw. Comparar con ambas y mirar el `--sweep`. Probado solo con un sistema sintético (8 micelas de 60 y 20 monómeros, una micela cruzando la caja): recupera 60 y 8. No se ha corrido sobre las trayectorias reales.

## Réplicas con semillas adicionales (2026-11-11)

En la corrida original (semilla 1) el tamaño de las micelas se congela hacia los 600-800 ns: 11 micelas en 3 % (Nn 90.9, Nw 104.4) y 9 en 6 % (Nn 111.1, Nw 131.5), sin cambios después. Con 1000 cadenas, N = 1000/(número de micelas), así que una sola corrida es una realización de un proceso estocástico (125 = 1000/8 y 167 ≈ 1000/6 en el artículo). Para ver la distribución se añaden réplicas de 1.5 µs:

    git pull
    WTS="3 6" SEEDS="2 3" US=1.5 ./scripts/make_S0a.sh
    ./scripts/lanzar_replicas.sh 6 2 3     # en la máquina de 6 %: 2 réplicas a la vez en la GPU
    ./scripts/lanzar_replicas.sh 3 2 3     # en la máquina de 3 %

`lanzar_replicas.sh` pone `MDRUN_FLAGS="-ntmpi 1 -ntomp 10"` (con GPU, GROMACS exige `-ntmpi` si se fija `-ntomp`) para repartir los 20 hilos entre las dos réplicas (`run.sh` lo usa si existe). No relanza si ya hay dos `mdrun` activos (usar `FORCE=1` para saltarlo). Analizar con `scripts/agregacion.py --begin 800` (el reparto se congela antes).

### Prolongar a 3 µs (2026-11-12)

Con las réplicas de 1.5 µs terminadas, se prolongan desde su punto de control. A mano (lo que se hizo en wkuqc1 para el 6 %):

    cd S0a/ctab_6wt_r2 && gmx convert-tpr -s md.tpr -extend 1500000 -o md_ext.tpr && nohup gmx mdrun -ntmpi 1 -ntomp 10 -s md_ext.tpr -cpi md.cpt -deffnm md > md_ext.out 2>&1 &

Automático (espera a que no haya ningún `gmx` y luego prolonga; no vuelve a extender si ya existe `md_ext.tpr`):

    nohup ./scripts/extender.sh 3 1500000 2 3 > extender.out 2>&1 &     # 3 %, semillas 2 y 3
    nohup ./scripts/extender.sh 6 0 1 > extender.out 2>&1 &              # semilla 1: su md.tpr ya es de 3 µs, solo se reanuda

Lanzar un solo `extender.sh` por máquina a la vez: varios esperando simultáneamente arrancarían todos juntos y pasarían de dos trabajos por GPU.

## Pendiente

- Correr `scripts/agregacion.py` sobre las trayectorias de S0a y compararlo con 125/167.
- Parametrizar BC (etapa A) siguiendo el mismo procedimiento.

## Estado de validación (2026-11-10)

Corrección: la primera versión calculaba mal los pasos de producción (100 000 pasos = 3 ns en vez de 3 µs). Corregido: 100 000 000 pasos a 30 fs. Con la versión errónea, 6 % p/p (85 184 beads) dio 1822 ns/día en una RTX 2000 Ada con GROMACS 2026.3 (medida corta de 3 ns, posible contención con otro trabajo en la misma GPU al inicio; provisional).


Probado con GROMACS 2025.6-dev (solo CPU, sin GPU): `grompp` acepta los dos sistemas; la minimización del sistema de 6 % p/p llegó a Fmax ≈ 298 en 5000 pasos (el límite ahora es 20 000); NVT de 2000 pasos a 2 fs sin errores (T ≈ 259 K a los 4 ps, aún relajando). No se ha corrido ninguna producción ni medido el número de agregación.

## AA_BC: referencia atomística del bencetonio (etapa A)

`AA_BC/btc_agua/`: catión de bencetonio (C27H42NO2+, 72 átomos) con GAFF2 y cargas AM1-BCC (antechamber/sqm, carga neta +1), en una caja de agua TIP3P (4190 moléculas, ≈5.5 nm) con 1 Cl- (iones de Joung-Cheatham para TIP3P). Parámetros y estructura construidos con AmberTools y convertidos con ParmEd; `btc.mol2` y `btc.frcmod` quedan como respaldo. Se probó con GROMACS 2026.3 (grompp, minimización, NVT/NPT/MD cortos; T ≈ 298 K).

Producción: 298 K, 1 bar, dt 2 fs, 50 ns, xtc cada 10 ps **solo del soluto y el Cl-** (`compressed-x-grps = non-Water`). Sirve para las distribuciones de enlaces y ángulos del modelo grueso (PyCGTOOL u otro).

```
cd AA_BC/btc_agua && nohup ./run.sh > run.out 2>&1 &
```

SMILES: `CC(C)(C)CC(C)(C)c1ccc(OCCOCC[N+](C)(C)Cc2ccccc2)cc1`

Análisis de la corrida de 50 ns (desde `AA_BC/btc_agua`, entorno con MDAnalysis; ambos leen solo `md.tpr` y `md.xtc`):

```
python3 -I ../check_btc.py --tpr md.tpr --xtc md.xtc --begin 5000     # integridad del BTC, Rg, Cl- libre
python3 -I ../mapeo_btc.py --tpr md.tpr --xtc md.xtc --begin 5000 --out btc_M3   # mapeo Martini 3 y distribuciones
python3 -I ../mapeo_btc.py --tpr md.tpr --xtc md.xtc --begin 5000 --out btc_M3v2 --mapeo v2   # C19 en la cuenta Q: anillo del bencilo simetrico
```

`mapeo_btc.py` aplica el mapeo de 11 cuentas (T1 T2 A1 A2 A3 E1 E2 Q B1 B2 B3, centro de masa con H) y escribe la trayectoria CG (`btc_M3_cg.gro/.xtc`) y los histogramas de enlaces, ángulos y diedros (`btc_M3_*.csv`). Las distancias entre cuentas de un anillo salen del centro de masa (≈0.21–0.22 nm); los enlaces de anillo del modelo CG se toman de la convención de Martini 3, no de ese valor.

### BTC en Martini 3 (una molécula)

`AA_BC/cg_btc/build_btc_cg.py` arma un BTC de 11 cuentas (mapeo v2) con 1 Cl⁻ en agua W (caja ≈5.4 nm) y `analiza_cg_btc.py` lo compara con las distribuciones atomísticas de `mapeo_btc.py --mapeo v2`. Tipos de partida: cola C1, anillos TC5 con restricciones de 0.29 nm (como BENZ de Martini 3), etoxi SN3ar (como DXE), amonio Q2 (como TMA y la cabeza del CTAB); enlaces y ángulos de la referencia atomística (k de enlace limitada a 17000).

```
cd AA_BC/cg_btc
python3 build_btc_cg.py --ff ../../ff --ini ../btc_agua/btc_M3v2_cg.gro --out base --ns 200
cd base && gmx grompp -f em.mdp -c system.gro -p topol.top -o em.tpr && gmx mdrun -deffnm em
gmx grompp -f md.mdp -c em.gro -p topol.top -o md.tpr -maxwarn 1 && gmx mdrun -deffnm md
python3 -I ../analiza_cg_btc.py --gro system.gro --xtc md.xtc --begin 10000
```

Resultado de partida (200 ns, 298 K): enlaces dentro de 0.005 nm de la referencia; Rg 0.484 frente a 0.467 nm y dimensión máxima 1.25 frente a 1.20 nm; Cl⁻ libre. Ángulos dentro de 4° salvo A1–A2–E1 (152° frente a 165°).

### Una micela de BC (Martini 3, 0.010 M)

`AA_BC/cg_btc/build_micela_cg.py` arma una micela de `--n` BTC preformada (cabezas Q hacia afuera, conformeros de `btc_conformeros.xyz`) más `--nlibres` BTC al azar, un Cl⁻ por BTC y NaCl 0.010 M, en una caja de agua W. Con 75 BTC en 23.2 nm la concentración total es 10.0 mM (micela de 60 + 15 libres). `run.sh` hace minimización, dos equilibraciones (dt 5 y 10 fs) y producción (dt 20 fs); `md.xtc` guarda solo el soluto cada 50 ps. `analiza_micela.py` da, por ventanas, número de micelas, Nagg de la mayor, BTC libres, Rg, κ², razón de ejes y unión de Cl⁻ (β; α = 1 - β).

```
cd AA_BC/cg_btc
python3 build_micela_cg.py --ff ../../ff --out micela_60 --n 60 --nlibres 15 --box 23.2 --nacl 0.010 --ns 5000
python3 build_micela_cg.py --ff ../../ff --out micela_45 --n 45 --nlibres 30 --box 23.2 --nacl 0.010 --ns 5000
python3 build_micela_cg.py --ff ../../ff --out micela_80 --n 80 --nlibres 10 --box 24.6 --nacl 0.010 --ns 5000
cd micela_60 && nohup ./run.sh > run.out 2>&1 &
python3 -I ../analiza_micela.py --gro soluto.gro --xtc md.xtc --ventana 500
```

Referencias de la literatura (BC en agua o NaCl 0.01 M, 20 °C): Nagg 52-65, micela oblata de 5.4-5.6 nm, α ≈ 0.15. Probado en CPU: minimización y 100 ps de equilibración sin errores; la micela inicial de 60 queda compacta (κ² 0.013, Rg 1.93 nm).
