# Pseudo-observação 3D de temperatura para o WRF (WRF+ML-DA)

Pipeline de pré-processamento que constrói uma pseudo-observação 3D de temperatura
(background do WRF + observações de múltiplas fontes, combinadas por krigagem/OI) para a
região amazônica, conforme a proposta em `ideia_geral.docx`. Domínio: Santarém-PA ao
centro, do Amazonas ao Maranhão, do Equador ao Mato Grosso.

Este repositório traz o código (`pseudo_obs/`), a proposta original, os artigos de
referência e exemplos reais de saída (`pseudo_obs/plot/output/` — HTML interativo e PNGs).
**Não traz os dados brutos de entrada** (muito grandes para o GitHub — ver "Dados de
entrada" abaixo para como consegui-los/organizá-los).

## Requisitos

- Python 3.10+ (desenvolvido e testado com 3.13).
- Dependências em `requirements.txt`:

  ```bash
  python3 -m venv .venv
  source .venv/bin/activate
  pip install -r requirements.txt
  conda install -c conda-forge wrf-python   # ver nota abaixo - nao instala por pip
  ```

  Núcleo do pipeline: `numpy`, `pandas`, `xarray`, `netCDF4` (engine do xarray pra abrir
  `.nc`), `scipy` (interpolação PCHIP + KDTree), `pyproj` (projeções Mercator/geoestacionária),
  `pykrige` (krigagem ordinária), `wrf-python` (diagnósticos `tk`/`uvmet` - temperatura e
  vento validados, usados em `build_casca.py`). Gráficos: `matplotlib`, `plotly`.
  `wrf-python` precisa ser instalado via **conda-forge**, não `pip` (o pip tenta compilar
  do fonte e falha em Python 3.13 - o conda-forge tem build pré-compilado). Nenhuma outra
  dependência de compilação pesada (não precisa de ESMF/xesmf — uma versão anterior usava,
  foi substituída por krigagem de verdade). `kaleido` é opcional, só necessário se
  você quiser exportar as figuras Plotly como PNG estático fora do navegador — nenhum script
  do pipeline depende dele.

## Dados de entrada

O pipeline **não** busca dados automaticamente — você precisa colocá-los em `data/input/`
antes de rodar, na estrutura abaixo. Cada arquivo é lido por um módulo específico; os nomes
exatos dos arquivos GOES/radiossonda/wrfinput ficam centralizados em `pseudo_obs/config.py`
(mude lá se seus nomes de arquivo forem diferentes).

```
data/input/
  wrfinput_d01                                   # saída do WRF real (idealizado ou não)
  goes/
    OR_ABI-L2-LVTPF-M6_G16_s..._c....nc            # GOES-16 (GOES-East) - obrigatório
  radiosonde/
    2023011100-82022.csv, ...-82026.csv, ...       # radiossondas "fixas" (perfil puro)
    2023011100-81405.csv                           # radiossonda com deriva (ex.: Cayenne)
    RS-STM-GPX-2024-01-11-00Z.csv                  # radiossonda de alta resolução (GPS)
  inmet/
    2023_dados_INMET.zip                           # estações de superfície INMET
```

### `wrfinput_d01`

Saída padrão do WRF (`real.exe`/`wrf.exe`), projeção **Mercator** (`MAP_PROJ=3` — outras
projeções não são suportadas hoje, ver `domain_mask.py`). Variáveis obrigatórias: `XLAT`,
`XLONG`, `T` (perturbação de temperatura potencial), `P`, `PB` (pressão perturbação/base),
`ZNU` (eta nos níveis de massa). Atributos globais obrigatórios: `TRUELAT1`, `TRUELAT2`,
`STAND_LON`, `CEN_LAT`, `CEN_LON`, `DX`, `DY`.

### GOES ABI L2 LVTP (`goes/*.nc`)

Produto "Legacy Vertical Temperature Profile" do GOES-16/17/18/19 (nível 2, canal ABI).
Variáveis usadas: `LVT(y,x,pressure)` (temperatura, K), `DQF_Overall(y,x)` (controle de
qualidade — só pixels com `DQF_Overall==0` são usados), `pressure(pressure)` (101 níveis
fixos), `x(x)`, `y(y)` (ângulos de varredura) e a variável de projeção
`goes_imager_projection` (com `perspective_point_height`, `semi_major_axis`,
`semi_minor_axis`, `longitude_of_projection_origin`, `sweep_angle_axis`). **Use GOES-East
(G16/G19)** para domínios na América do Sul — GOES-West (G18) não cobre a Amazônia com boa
qualidade (ver "Decisões não óbvias" abaixo). Baixe em
https://www.star.nesdis.noaa.gov/goesr/ ou via AWS Open Data (`noaa-goes16`/`noaa-goes19`).

### Radiossondas "fixas" (`radiosonde/<AAAAMMDDHH>-<codigo_OMM>.csv`)

Perfil vertical puro, sem lat/lon no arquivo (a posição vem de `station_tables.py`, uma
tabela com as coordenadas dessas estações espeíficas, obtida do IGRA2/NOAA — se usar outras
estações, adicione lá). Colunas obrigatórias (nessa ordem, nomes exatos):

```
pressure_hPa, geopotential height_m, temperature_C, dew point temperature_C,
ice point temperature_C, relative humidity_%, humidity wrt ice_%, mixing ratio_g/kg,
wind direction_degree, wind speed_m/s
```

O prefixo `<AAAAMMDDHH>` do nome do arquivo (ex.: `2023011100`) precisa bater com
`config.RADIOSONDE_FIXED_GLOB`/os nomes individuais montados em `point_cloud.py` — ajuste
`config.RADIOSONDE_FIXED_CODES` se trocar as estações.

### Radiossondas com deriva (`radiosonde/2023011100-81405.csv`, `RS-STM-GPX-*.csv`)

Duas variantes suportadas hoje (cada uma com seu próprio parser em
`load_radiosonde_drift.py`/`point_cloud.py`):
- **Estilo Cayenne** (perfil clássico + deriva): `time, longitude, latitude, pressure_hPa,
  geopotential height_m, temperature_C, dew point temperature_C, ice point temperature_C,
  relative humidity_%, humidity wrt ice_%, mixing ratio_g/kg, wind direction_degree,
  wind speed_m/s`.
- **Estilo RS-STM-GPX** (alta taxa de amostragem, GPS, sobe+desce no mesmo arquivo):
  `Epoch, Temperature, Relative humidity, Dew point, Pressure, Latitude, Longitude,
  Altitude, Speed, Heading, Climb, XDATA`. Subida/descida são separadas automaticamente
  pelo pico de altitude (`qc_filter_rs_gpx` + `nanargmax` em `load_radiosonde_drift.py`).

### INMET (`inmet/2023_dados_INMET.zip`)

Zip com 1 CSV por estação automática, baixado direto do
[portal do INMET](https://bdmep.inmet.gov.br/) (dados horários). Cada CSV tem 8 linhas de
cabeçalho (`REGIAO`, `UF`, `ESTACAO`, `CODIGO (WMO)`, `LATITUDE`, `LONGITUDE`, `ALTITUDE`,
`DATA DE FUNDACAO`, separador `;`, decimais com `,`) seguidas da série horária (`Data`,
`Hora UTC`, pressão, temperatura, umidade, vento etc.). O pipeline filtra por lat/lon do
cabeçalho (não pelo nome da estação) e pela data/hora-alvo (`config.TARGET_DATE_INMET`,
`config.TARGET_HOUR_UTC`).

## Como rodar (passo a passo)

```bash
# 1. clone e instale as dependencias
git clone git@github.com:Science-DFix/WRF_WRFDA_ML.git
cd WRF_WRFDA_ML
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

# 2. coloque os dados brutos em data/input/ (ver secao "Dados de entrada" acima)
mkdir -p data/input/{goes,radiosonde,inmet}
# cp /caminho/do/seu/wrfinput_d01        data/input/
# cp /caminho/do/seu/OR_ABI-L2-LVTPF-*.nc data/input/goes/
# cp /caminho/das/suas/radiossondas/*.csv data/input/radiosonde/
# cp /caminho/do/seu/dados_INMET.zip      data/input/inmet/

# 3. rode o pipeline completo (passos 1-6, ~30-60s dependendo da densidade de obs)
python -m pseudo_obs.run_pipeline

# 4. gere os graficos (cada um le data/output/, gera sua propria saida em
#    pseudo_obs/plot/output/ - pode rodar so os que interessar)
python -m pseudo_obs.plot.build_volume
python -m pseudo_obs.plot.build_locations
python -m pseudo_obs.plot.build_slices
python -m pseudo_obs.plot.build_stacked_levels
python -m pseudo_obs.plot.build_level_comparison 850   # nivel especifico, em hPa
```

Saída esperada do passo 3 (exemplo real, com os dados de exemplo usados no desenvolvimento):

```
=== Passo 1: construindo a casca ===
casca: grade (213, 275), 44 niveis eta nativos (pressao real 53 a 1013 hPa, varia por coluna/terreno)
=== Passo 2: radiossondas fixas ===
=== Passo 3: radiossondas com deriva ===
=== Passo 4: GOES LVTP ===
=== Passo 5: estacoes de superficie INMET ===
=== Passo 6: interpolacao da temperatura com krigagem (OI) ===
pseudo_obs_temperature.nc: 44/44 niveis krigados, 27518 pontos usados, variancia media de krigagem = 0.44 K^2
...
Pseudo-observacao de temperatura salva em data/output/pseudo_obs_temperature.nc
```

Se um passo específico falhar (ex.: formato de arquivo diferente do esperado), cada módulo
pode ser rodado isoladamente para depurar, ex.: `python -m pseudo_obs.load_inmet_surface`
ou `python -m pseudo_obs.build_casca`.

## Layout de diretórios

```
data/
  input/            dados brutos (nunca modificados pelo pipeline; NAO versionado no git)
    wrfinput_d01        grade/condição inicial real do WRF (Mercator, 275x213, 44 níveis eta)
    goes/               GOES-16 (ABI L2 LVTP) - satélite usado; GOES-18 mantido só de referência
    radiosonde/         radiossondas fixas (8 estações) + com deriva (Cayenne, RS-STM-GPX)
    inmet/              estações de superfície INMET (zip com ~567 estações)
  output/           saída do pipeline (gerada por run_pipeline.py; NAO versionado no git)
    casca_template.nc       grade 3D de referência (lat/lon/pressão por coluna) + background
    domain_check_report.csv relatório de quais observações caem dentro/fora da casca
    pseudo_obs_temperature.nc  produto final (background + krigagem, ver "Saída final" abaixo)
    radiosonde_fixed/, radiosonde_drift/, goes_lvtp/, inmet_surface/  saídas de QC por fonte

pseudo_obs/         código do pipeline (1 módulo = 1 responsabilidade)
  config.py             única fonte de verdade dos caminhos e parâmetros (ver abaixo)
  domain_mask.py         projeção Mercator do WRF + teste de contenção na grade
  met_utils.py           conversões meteorológicas + interpolação vertical (PCHIP)
  station_tables.py      coordenadas das radiossondas fixas (fonte: IGRA2/NOAA)
  build_casca.py          [passo 1] grade 3D de referência + temperatura de background
  load_radiosonde_fixed.py, load_radiosonde_drift.py,
  load_goes_lvtp.py, load_inmet_surface.py    [passos 2-5] geolocalização/QC por fonte
  point_cloud.py          nuvem de pontos de temperatura (todas as fontes, sem colapsar)
  interpolate_kriging.py  [passo 6] krigagem ordinária (OI) por nível + mistura com background
  run_pipeline.py         orquestra os passos 1-6
  plot/                   scripts de visualização (ver "Gráficos" abaixo)
    output/                 HTML/PNG/PDF gerados - versionado (SAO figuras de autoria propria)

artigo/             PDFs de referência bibliográfica
ideia_geral.docx     proposta original do projeto
```

## As 6 etapas do pipeline, em detalhe

Cada etapa é um módulo com uma função `main()` que pode ser rodada isolada
(`python -m pseudo_obs.<modulo>`) além de ser chamada por `run_pipeline.py`.

### Passo 1 — `build_casca.py`

**Lê**: `wrfinput_d01` (`config.WRFINPUT_PATH`).
**Calcula**: `pressure_hpa` e `temperature_background_K` via diagnósticos `wrf-python`
(`"pressure"` e `"tk"`), direto nos 44 níveis eta nativos (`ZNU`) — sem interpolação
vertical, já que o background já nasce nesses níveis. Também extrai o vento (`"uvmet"`,
já destaggerado pros pontos de massa e rotacionado pra coordenadas terrestres) e calcula
`wind_angle_deg` por nível (ângulo da média **vetorial** do vento no domínio) - usado pela
krigagem anisotrópica no passo 6.
**Escreve**: `data/output/casca_template.nc` com `lat`, `lon` (2D, `south_north x
west_east`), `level` (índice 0-43), `eta` (ZNU, 1D), `pressure_hpa` (3D, varia por coluna —
terreno-seguidor), `pressure_hpa_mean` (1D, média no domínio, só para rótulos/gráficos),
`temperature_background_K` (3D) e `wind_angle_deg` (1D).

### Passos 2-5 — `load_radiosonde_fixed.py`, `load_radiosonde_drift.py`, `load_goes_lvtp.py`, `load_inmet_surface.py`

Cada um lê sua fonte bruta, geolocaliza contra a casca (`domain_mask.DomainProjection`,
projeção Mercator real — não bounding-box) e escreve um relatório de QC em
`data/output/<fonte>/`. **Não interpolam** — só validam/organizam. Detalhes por fonte:

- **`load_radiosonde_fixed`**: junta cada perfil com a coordenada da estação
  (`station_tables.py`), testa contenção na casca, interpola (PCHIP) pro eixo de pressão
  médio só para o relatório de QC. Estações fora do domínio (ex.: Tabatinga, Cruzeiro do
  Sul, Rio Branco nos dados de exemplo) ficam marcadas `FORA` e não entram na krigagem.
- **`load_radiosonde_drift`**: separa subida/descida do RS-STM-GPX pelo pico de altitude;
  testa cada ponto (não só o lançamento) contra o domínio.
- **`load_goes_lvtp`**: calcula lat/lon de cada pixel a partir da projeção geoestacionária
  (`goes_imager_projection`), coloca (nearest-neighbor) cada coluna da casca com o pixel
  de boa qualidade (`DQF_Overall==0`) mais próximo, dentro de uma tolerância
  (`config.GOES_COLLOCATION_MAX_DIST_GRIDPTS`). Isso é um diagnóstico à parte — a nuvem de
  pontos real que alimenta a krigagem (passo 6) usa `point_cloud.from_goes`, que lê o
  arquivo bruto direto.
- **`load_inmet_surface`**: abre o zip sem extrair tudo, lê só o cabeçalho (8 linhas) de
  cada estação pra testar contenção por lat/lon (não por nome/UF), e só descompacta de
  verdade as que caem dentro do domínio.

### Passo 6 — `interpolate_kriging.py` (com `point_cloud.py`)

1. `point_cloud.build_point_cloud` monta uma nuvem de pontos `(lat, lon, pressure_hpa,
   temperature_K, source)` juntando as 4 fontes (cada radiossonda com deriva contribui um
   ponto por nível/registro — não colapsa num perfil só).
2. Descarta pontos fora do domínio horizontal (`domain_mask`) e, pra cada ponto restante,
   `point_cloud.assign_to_levels` acha a coluna (i,j) mais próxima da grade, pega o **perfil
   de pressão real daquela coluna** (não um eixo global) e só aceita o ponto se a pressão
   dele estiver dentro do alcance físico local (entre o topo do modelo e a superfície real
   ali) — fora disso, o ponto é **excluído**, nunca forçado no nível mais próximo
   disponível.
3. Pra cada um dos 44 níveis com pontos suficientes (`config.KRIGING_MIN_POINTS`), agrupa
   pontos quase duplicados na mesma célula da grade (evita matriz mal-condicionada),
   ajusta um variograma (`config.KRIGING_VARIOGRAM_MODEL`, exponencial) e krига
   (`pykrige.OrdinaryKriging`, backend `"C"`, janela móvel de
   `config.KRIGING_N_CLOSEST_POINTS` pontos) a grade inteira em coordenadas Mercator
   (metros — `domain_mask.grid_axes()`), de forma **anisotrópica**: a correlação é
   alongada na direção do vento do background daquele nível (`casca["wind_angle_deg"]`,
   `config.KRIGING_ANISOTROPY_SCALING`) em vez de igual em todas as direções — ver
   "Decisões não óbvias" abaixo.
4. Mistura o resultado da krigagem com o background pela confiança
   (`1 - variância/patamar_do_variograma`) — ver "Saída final" abaixo.

**Escreve**: `data/output/pseudo_obs_temperature.nc`.

### Como as radiossondas com deriva são tratadas (movimento de verdade, não 1 coluna fixa)

Uma radiossonda comum (fixa) fica associada a **1 único par lat/lon** (a posição da estação
em terra) — todos os níveis do perfil compartilham essa mesma coordenada horizontal, o que
faz sentido porque a estação não se move. Uma radiossonda **com deriva** (Cayenne,
RS-STM-GPX) é diferente: o balão sobe (e no caso do RS-STM-GPX, desce também) carregado
pelo vento, e cada nível/registro do perfil tem seu **próprio** lat/lon, medido por GPS —
em subidas até a estratosfera não é raro o balão se deslocar dezenas de km da posição de
lançamento.

O pipeline preserva esse deslocamento em vez de simplificar pra 1 coluna:

- `point_cloud.from_radiosonde_drift()` lê `latitude`/`longitude` (Cayenne) ou
  `Latitude`/`Longitude` (RS-STM-GPX) **linha a linha** direto do CSV bruto — cada leitura
  de temperatura vira um ponto independente `(lat, lon, pressão, temperatura)` com a sua
  própria posição real, nunca a posição de lançamento repetida pra todos os níveis.
- `point_cloud.assign_to_levels()` (passo 6) processa cada ponto pela **sua própria**
  coordenada: acha a coluna (i,j) da grade mais próxima *daquele ponto especificamente* e
  testa a pressão contra o perfil físico *daquela coluna* — então, conforme o balão deriva,
  pontos de um mesmo voo podem cair em colunas horizontais bem diferentes da casca (e até
  serem excluídos individualmente, se a deriva levar o balão pra fora do domínio ou pra uma
  pressão fora do alcance da coluna local naquele ponto).
- A krigagem (passo 6, item 3) então enxerga os pontos de uma sondagem com deriva
  espalhados pelas colunas da grade que eles realmente atravessaram, em vez de todos
  empilhados artificialmente numa única coluna vertical.
- A separação subida/descida do RS-STM-GPX (`qc_filter_rs_gpx` + pico de altitude em
  `load_radiosonde_drift.py`) é só uma organização para o relatório de QC da fase 2 — não
  afeta o passo 6, onde cada registro (subida ou descida) já entra como seu próprio ponto
  de qualquer forma.
- Contraste: `point_cloud.from_radiosonde_fixed()` faz o oposto de propósito — repete a
  mesma lat/lon da tabela `station_tables.py` pra todos os níveis daquele perfil, porque ali
  sim a posição é fixa.

Isso é visível no gráfico `build_locations.py` (painéis "Radiossonda deriva — subida" e
"— descida" em `localizacao_pontos.html`): os pontos formam um rastro espalhado no espaço,
não um ponto único repetido.

## Gráficos (`pseudo_obs/plot/`)

Todos leem `data/output/` (rode o pipeline antes) e escrevem em `pseudo_obs/plot/output/`
— já incluído neste repositório como exemplo real do que o pipeline produz.

| Script | O que mostra | Saída |
|---|---|---|
| `build_volume.py` | Volume 3D translúcido (`go.Volume`) do campo final, todos os 44 níveis | `volume_3d.html` |
| `build_locations.py` | Onde cada fonte entrou (2D), um painel por fonte (radiossonda fixa, deriva subida/descida, GOES, INMET) | `localizacao_pontos.html` |
| `build_slices.py` | Fatias 2D (heatmap) nível a nível, cobrindo os 44 níveis inteiros, 3 por figura | `fatias_niveis.html` |
| `build_stacked_levels.py` | Níveis empilhados em perspectiva 3D (matplotlib, estilo figura de artigo), 3 por figura, todos os 44 níveis | `niveis_empilhados/*.png` + `niveis_empilhados.pdf` |
| `build_level_comparison.py <hPa>` | Background vs. pseudo-obs vs. diferença, num nível específico (CLI) | `comparacao_<hPa>hpa.png` |

Paleta compartilhada em `pseudo_obs/plot/palette.py`: diverging azul→branco→laranja, branco
sempre ancorado em 0°C (`palette.symmetric_range`), usada em todos os gráficos de
temperatura.

**`com_background/` vs. `sem_background/`** (branch `reduz-olho-de-boi`): os exemplos
incluídos no repo estão duplicados nessas duas subpastas, geradas rodando o pipeline com
`config.USE_MODEL_BACKGROUND = True` e `= False` respectivamente (ver "Decisões não
óbvias"). `build_volume.py` e `build_stacked_levels.py` **não têm versão em
`sem_background/`** - ambos quebram com NaN espalhado pela grade (não só em níveis
inteiros): `go.Volume` do Plotly não renderiza com qualquer NaN parcial, e o
`matplotlib.colors.Normalize` de `build_stacked_levels.py` quebra quando `vmin`/`vmax` de
um nível saem NaN (nível inteiro sem nenhuma célula confiável). Corrigir isso é possível
mas não trivial (precisaria mascarar/recortar a malha antes de plotar) - fora do escopo
desse teste pontual.

### Saída final: `pseudo_obs_temperature.nc`

- `temperature_background_K` — background puro do WRF.
- `temperature_kriged_K` — krigagem "crua", sem mistura (diagnóstico).
- `temperature_analysis_K` — **produto final**: mistura ponderada
  `peso*kriged + (1-peso)*background`, onde `peso = 1 - variância/patamar_do_variograma`
  (tende ao background longe de observação, como um incremento de assimilação de verdade).
  Com `config.USE_MODEL_BACKGROUND=False` (modo de teste, ver "Decisões não óbvias"), vira
  a krigagem pura das observações, com NaN onde não há cobertura suficiente.
- `pressure_hpa` (3D, por coluna), `pressure_hpa_mean` (1D, referência/rótulo).
- `wind_angle_deg` (1D) — ângulo do vento (background) usado como `anisotropy_angle` na
  krigagem daquele nível.
- `kriging_variance`, `confidence_weight`, `n_obs_used`, `level_kriged` — diagnósticos por
  nível.

## Decisões não óbvias (por que, não só o quê)

- **Níveis eta nativos do WRF, não pressão emprestada do GOES**: a versão anterior usava os
  101 níveis fixos do produto GOES LVTP como eixo vertical da casca, truncados só pelo topo
  do modelo - nunca pela superfície real, que varia com o terreno (0 a 1454 m no domínio).
  Resultado: níveis como 1100 hPa apareciam na casca sem existir em coluna nenhuma do WRF
  (pressão de superfície máxima real é ~1013 hPa). Corrigido usando os 44 níveis eta nativos
  (`bottom_top`) - por construção, o nível mais baixo é sempre a superfície real de cada
  coluna, então nunca existe "pressão abaixo do chão". Efeito colateral bom: eliminou os
  níveis 100% sem background que a versão anterior tinha perto da superfície.
- **GOES-16, não GOES-18**: GOES-18 ("GOES-West", subponto -137W) tem 0 pixels de boa
  qualidade dentro do domínio (Amazônia fica no limbo do disco visível dele). GOES-16
  ("GOES-East", subponto -75W) cobre de verdade (~40% das colunas da casca). GOES-18 fica
  em `data/input/goes/` só de referência/comparação.
- **Krigagem com variograma exponencial + mistura por confiança** (não krigagem "pura"):
  krigagem isotrópica sozinha cria efeito "olho de boi" ao redor de estações isoladas
  (exatamente o problema que o projeto quer evitar do 3DVAR). A mistura pondera pela
  variância de krigagem relativa ao patamar do variograma, então o resultado tende ao
  background longe de qualquer observação, em vez de extrapolar indefinidamente.
- **Decimação espacial do GOES antes da krigagem** (`GOES_PIXEL_DECIMATION`): sem isso, um
  satélite com cobertura real gera ~800 mil pontos (pixels x níveis), inviável para
  krigagem exata por nível (já causou estouro de memória). A resolução nativa do GOES
  (~2-4 km na visada oblíqua daqui) é bem mais fina que a grade do WRF (8.1 km), então
  reduzir densidade não perde informação real.
- **Agrupamento de pontos por célula antes de krigar** (`interpolate_kriging._dedupe_by_cell`):
  pontos quase duplicados (ex.: pixel GOES bem em cima de uma estação) deixam a matriz de
  krigagem mal-condicionada ("singular matrix").
- **Krigagem anisotrópica, dependente do vento** (`KRIGING_ANISOTROPY_SCALING`, branch
  `reduz-olho-de-boi`): mesmo com a mistura por confiança, ainda sobrava um resíduo de
  "olho de boi" circular perto de fontes muito densas e isoladas (o RS-STM-GPX em
  Santarém, com milhares de leituras de um único voo). Causa: krigagem isotrópica dá peso
  igual em todas as direções, mas uma anomalia atmosférica real se estende na direção do
  vento, não em círculo. Corrigido esticando a correlação ao longo do vento do background:
  `pykrige.OrdinaryKriging(..., anisotropy_scaling=4.0, anisotropy_angle=wind_angle_deg[nível])`.
  A convenção de ângulo do pykrige foi conferida na fonte
  (`pykrige.core._adjust_for_anisotropy`) e validada com um teste sintético antes de usar:
  `anisotropy_angle` é o ângulo em graus, **anti-horário a partir do Leste/+X**, do eixo de
  **maior** correlação (`anisotropy_scaling > 1` alonga esse eixo; `1.0` = isotrópico).
  `wind_angle_deg` vem da média **vetorial** do vento (`U`,`V` médios no domínio, por
  nível, depois `atan2`) - nunca da média direta dos ângulos, que dá resultado errado pra
  grandezas circulares. Testado com `anisotropy_scaling` de 1 a 8: em 2.0 o efeito era
  visualmente sutil demais na escala de cores do domínio inteiro; em 8.0 ficava exagerado;
  4.0 deixa a mancha visivelmente alongada (não mais um pico simétrico) sem parecer
  artificial, sem piorar a taxa de sucesso da krigagem (continua 44/44 níveis).
- **Temperatura e vento via `wrf-python`, não fórmulas manuais** (mesma branch): `tk`
  (temperatura real) e `uvmet` (vento U/V já destaggerado dos pontos staggered pra pontos
  de massa, e rotacionado pra coordenadas terrestres - correto independente da projeção do
  domínio) substituíram o cálculo manual (`theta=T+300`, Poisson) em `build_casca.py`.
  Conferido numericamente antes de trocar: `tk` bate com o cálculo manual a menos de
  3×10⁻⁵ K de diferença (arredondamento de ponto flutuante) - a fórmula manual já estava
  certa, mas `wrf-python` é a fonte validada, e de quebra já entrega o vento destaggerado
  que a krigagem anisotrópica precisa (sem ter que fazer isso na mão). Instalar via
  `conda install -c conda-forge wrf-python`, não `pip install` (o pip tenta compilar do
  fonte e falha em Python 3.13; o conda-forge tem build pré-compilado).
- **Paleta de temperatura**: diverging azul→branco→laranja, branco sempre ancorado em 0°C
  (`pseudo_obs/plot/palette.py`), não uma paleta sequencial — deixa claro onde fica o
  congelamento e separa frio de quente à primeira vista.
- **`config.USE_MODEL_BACKGROUND` (modo de teste/diagnóstico, branch `reduz-olho-de-boi`)**:
  liga/desliga o uso do background do WRF como rede de segurança da análise. Desligado,
  `temperature_analysis_K` vira a krigagem **pura** das observações - nenhum valor do
  modelo entra em lugar nenhum. Serve pra enxergar, sem "photoshop" do modelo, onde a
  cobertura real de observações de fato sustenta a análise sozinha (bom pra avaliar se a
  densidade de estações é suficiente antes de confiar na mistura). Achado ao testar: a
  krigagem nunca "para" de verdade longe de observações (o variograma exponencial só se
  aproxima do patamar assintoticamente, nunca zera a confiança de fato) - sem um corte, o
  modo de teste preencheria a grade inteira mesmo sem observação nenhuma por perto, o que
  contraria o propósito do modo. Corrigido mascarando (NaN) células com
  `confidence_weight <= config.MIN_CONFIDENCE_NO_BACKGROUND` (0.05). Resultado na
  superfície (nível mais escasso de observação): ~32% da grade fica sem dado, contra
  ~0.4-1% nos níveis médios/altos (700-200 hPa, com cobertura densa de radiossonda+GOES) -
  gradiente que confirma que a análise é mais confiável em altitude do que perto do chão
  neste domínio.

## Próximo passo em aberto

Krigagem anisotrópica/dependente do vento (a proposta original sempre previu isso) — hoje a
krigagem é isotrópica, então ainda sobra algum padrão circular de influência ao redor de
estações isoladas (bem mais suave depois da mistura com background, mas não eliminado).
