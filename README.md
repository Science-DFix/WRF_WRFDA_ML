# Pseudo-observação 3D de temperatura para o WRF (WRF+ML-DA)

Pipeline de pré-processamento que constrói uma pseudo-observação 3D de temperatura
(background do WRF + observações de múltiplas fontes, combinadas por krigagem/OI) para a
região amazônica, conforme a proposta em `ideia_geral.docx`.

## Como rodar

```bash
python -m pseudo_obs.run_pipeline
```

Roda as 6 etapas do pipeline (abaixo) de ponta a ponta e grava tudo em `data/output/`.

Gráficos (rodar depois do pipeline, cada um gera sua própria saída em
`pseudo_obs/plot/output/`):

```bash
python -m pseudo_obs.plot.build_volume            # volume 3D translúcido (todos os níveis)
python -m pseudo_obs.plot.build_locations         # localização 2D dos pontos usados, por fonte
python -m pseudo_obs.plot.build_slices            # fatias 2D (heatmap), todos os níveis
python -m pseudo_obs.plot.build_stacked_levels    # níveis empilhados em 3D (estilo artigo), todos os níveis
```

## Layout de diretórios

```
data/
  input/            dados brutos (nunca modificados pelo pipeline)
    wrfinput_d01        grade/condição inicial real do WRF (Mercator, 275x213, 44 níveis eta)
    goes/               GOES-16 (ABI L2 LVTP) - satélite usado; GOES-18 mantido só de referência
    radiosonde/         radiossondas fixas (8 estações) + com deriva (Cayenne, RS-STM-GPX)
    inmet/              estações de superfície INMET (zip com ~567 estações)
  output/           saída do pipeline (gerada por run_pipeline.py, pode apagar e regerar)
    casca_template.nc       grade 3D de referência (lat/lon/pressão) + temperatura de background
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
  plot/                   scripts de visualização (ver "Como rodar")

artigo/             PDFs de referência bibliográfica
ideia_geral.docx     proposta original do projeto
```

## As 6 etapas do pipeline

1. **`build_casca`** — grade 3D de referência: lat/lon do `wrfinput_d01` (Mercator real, não
   aproximação em graus) + os **44 níveis eta (sigma) nativos do WRF** como eixo vertical
   (não um eixo de pressão emprestado) + temperatura de background do WRF direto nesses
   níveis (via `T+300` e fórmula de Poisson com `P+PB`, sem interpolação vertical - já está
   nos níveis certos). Como eta é terreno-seguidor, a pressão de cada nível **varia por
   coluna** (`pressure_hpa(level, south_north, west_east)`, não um vetor 1D) - o nível mais
   baixo é sempre a superfície real daquela coluna, nunca uma pressão "abaixo do chão".
2-5. **`load_radiosonde_fixed`, `load_radiosonde_drift`, `load_goes_lvtp`,
   `load_inmet_surface`** — geolocalização e controle de qualidade de cada fonte contra a
   casca (radiossondas fixas via tabela IGRA2, radiossondas com deriva ponto a ponto,
   GOES via projeção geoestacionária + filtro de qualidade DQF, INMET por lat/lon do
   cabeçalho). Não fazem interpolação espacial — só validam e organizam.
6. **`interpolate_kriging`** — reúne a nuvem de pontos de todas as fontes
   (`point_cloud.py`), atribui cada ponto à coluna (i,j) mais próxima e ao nível eta mais
   próximo **dentro do perfil de pressão real daquela coluna** (`point_cloud.assign_to_levels`)
   - pontos cuja pressão fica fora do alcance físico da coluna (abaixo do topo do modelo ou
   acima da superfície local) são excluídos, não forçados no nível mais próximo disponível.
   Krига (Ordinary Kriging, `pykrige`) a grade inteira por nível, em coordenadas Mercator
   (metros).

### Saída final: `pseudo_obs_temperature.nc`

- `temperature_background_K` — background puro do WRF.
- `temperature_kriged_K` — krigagem "crua", sem mistura (diagnóstico).
- `temperature_analysis_K` — **produto final**: mistura ponderada
  `peso*kriged + (1-peso)*background`, onde `peso = 1 - variância/patamar_do_variograma`
  (tende ao background longe de observação, como um incremento de assimilação de verdade).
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
- **Paleta de temperatura**: diverging azul→branco→laranja, branco sempre ancorado em 0°C
  (`pseudo_obs/plot/palette.py`), não uma paleta sequencial — deixa claro onde fica o
  congelamento e separa frio de quente à primeira vista.

## Próximo passo em aberto

Krigagem anisotrópica/dependente do vento (a proposta original sempre previu isso) — hoje a
krigagem é isotrópica, então ainda sobra algum padrão circular de influência ao redor de
estações isoladas (bem mais suave depois da mistura com background, mas não eliminado).
