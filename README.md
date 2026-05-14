# T3A sweep — Re × mesh × turbulence-model

Bu paket OpenFOAM v2312 T3A flat-plate tutorial'ından (kOmegaSSTLM) türetildi.
Tek case içinde **Reynolds sweep + mesh independence + iki transition modeli**
karşılaştırması yapar.

## Fizik

T3A: ERCOFTAC flat plate, **Tu = 3.3%** (yüksek turbulence) → **bypass transition**.

Bu yüzden:
- **kOmegaSSTLM** (Langtry-Menter γ-Re_θ) ve **SpalartAllmarasBCM** (Medida-Baeder)
  doğru fiziksel modeller.
- **eN method burada UYGUN DEĞİL** (eN sadece doğal/TS-dalga transition'da çalışır,
  bypass mekanizmasında değil). NLF/Eppler validasyonların eN için yeterli.

Reference: Roach, P.E. & Brierley, D.H. (1990), ERCOFTAC test case T3A.

## Default sweep

```text
Re_inlet:   360000  500000  750000
Mesh:       coarse  medium  fine
Model:      kOmegaSSTLM  SpalartAllmarasBCM
```

→ Toplam 18 çalıştırma. Re=360k orijinal T3A deneyi (U=5.4 m/s).

Mesh ölçeklemesi blockMeshDict'in hex `(nx ny nz)` sayılarını çarpar:
- coarse = ×0.7
- medium = ×1.0 (tutorial default)
- fine   = ×1.5

## Çalıştırma

```bash
# OF bashrc'yi guvenli yukle (strict mode olmadan)
set +e +u +o pipefail
source /usr/lib/openfoam/openfoam2312/etc/bashrc

cd /path/to/T3A_new
chmod +x Allrun Allclean plot_compare.py

# Hizli test (tek case)
RE_LIST="360000" MESH_LIST="medium" MODEL_LIST="kOmegaSSTLM" ./Allrun

# Tam sweep
./Allrun

# Karsilastirma plotlari
python3 plot_compare.py
```

## Çıktılar

```text
results/Re360000_kOmegaSSTLM_medium/
    log.blockMesh
    log.checkMesh
    log.simpleFoam
    postProcessing/
        wallShearStress/
        wallShearStressGraph/
        kGraph/                  (kOmega modelleri icin)
    CASE_INFO.txt
    blockMeshDict
    turbulenceProperties

plots/
    Cf_Re360000.png    (her Re icin mesh+model overlay)
    Cf_Re500000.png
    Cf_Re750000.png
```

## SpalartAllmarasBCM hakkında

OF v2312'de **standart değil**. Eğer `libSpalartAllmarasBCM.so` daha önce
derlenmediyse, `MODEL_LIST="kOmegaSSTLM"` ile sadece LM modelini çalıştır:

```bash
MODEL_LIST="kOmegaSSTLM" ./Allrun
```

Ya da `MODEL_LIST="kOmegaSSTLM SpalartAllmaras"` ile standart (transition'sız) SA'yı
referans olarak ekleyebilirsin.

## Parametre referansı

| Env değişkeni | Default | Açıklama |
|---------------|---------|----------|
| `RE_LIST` | `360000 500000 750000` | inlet Reynolds (per meter) |
| `MESH_LIST` | `coarse medium fine` | mesh ölçek seti |
| `MODEL_LIST` | `kOmegaSSTLM SpalartAllmarasBCM` | RAS modelleri |
| `END_TIME` | `1000` | simpleFoam iterasyon limiti |

Re = U·L/ν şeklinde, L=1.0 m referans. U = Re·ν / L.
T3A'da plate uzunluğu 3 m, ν = 1.5e-5, Tu = 3.3%.

Boundary conditions her Re için:
- U_inlet = Re · ν
- k_inlet = 1.5 (Tu · U)²
- ω_inlet = k / (ν · 10)    (νt/ν = 10)
- nuTilda_inlet = ν · 10
