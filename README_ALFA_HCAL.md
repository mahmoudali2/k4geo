# k4geo with the ALFA hybrid HCal + muon system

This is the branch `muon_v02` of https://github.com/mahmoudali2/k4geo (PR key4hep/k4geo#615)
plus four files that are **not committed** (see them with `git status`):

| File | What it is |
|---|---|
| `detector/muonSystem/muonSystem_o1_v02.cpp` | the layer-sequence builder (iron absorbers + sensitive tile layers), with calorimeter options |
| `FCCee/ALFA/compact/ALFA_o1_v00/HybridHCalMuonSystem_o1_v00.xml` | the hybrid HCal + muon system: 12 sides, 36x36 cm boards, 3x3 cm cells; 40 layers in 2 m + 4 layers in 70 cm |
| `FCCee/ALFA/compact/ALFA_o1_v00/ALFA_o1_v00_HybridHCalMuon.xml` | ALFA master file that includes the hybrid system |
| `FCCee/ALFA/compact/ALFA_o1_v00/materials.xml` | ALFA materials + polystyrene, steel and PCB for the tiles |

Do not use the original ALFA master `ALFA_o1_v00.xml` for this study: it does not include the hybrid system.

## 1. Build (lxplus or any EL9 machine with CVMFS)

```bash
source /cvmfs/sw-nightlies.hsf.org/key4hep/setup.sh
cd k4geo_alfa_hybrid_hcal
cmake -S . -B build -DCMAKE_INSTALL_PREFIX=install
cmake --build build -j 8
cmake --install build
source install/bin/thisk4geo.sh      # every new shell: setup.sh first, then this line
```

## 2. Look at the geometry

```bash
geoDisplay FCCee/ALFA/compact/ALFA_o1_v00/ALFA_o1_v00_HybridHCalMuon.xml
```

## 3. Simulate a few particles

```bash
ddsim --compactFile FCCee/ALFA/compact/ALFA_o1_v00/ALFA_o1_v00_HybridHCalMuon.xml \
      --enableGun --gun.particle pi- --gun.energy "20*GeV" --gun.distribution uniform \
      --numberOfEvents 20 --random.seed 12345 --outputFile sim_pi.edm4hep.root
```

The hits of the hybrid system are in the collection `HybridHCalMuonCollection`.

## 4. Notes

- Change the number of layers or the absorber thickness in `HybridHCalMuonSystem_o1_v00.xml`
  (`<layers repeat="N">` groups), rerun geoDisplay and ddsim.
- `<sensitive type="calorimeter"/>` gives calorimeter hits (energy per cell); `type="tracker"` gives tracker hits.
- Overlap check after every geometry change (see the DD4hep `checkOverlaps.py` script).

If you rebuild after a change in the `.cpp`, only `cmake --build build -j 8 && cmake --install build` is needed.
