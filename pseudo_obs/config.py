"""Configuração central do pipeline de pseudo-observação 3D (WRF+ML-DA)."""

from pathlib import Path

ROOT_DIR = Path(__file__).resolve().parent.parent
DATA_INPUT_DIR = ROOT_DIR / "data" / "input"
OUTPUT_DIR = ROOT_DIR / "data" / "output"

WRFINPUT_PATH = DATA_INPUT_DIR / "wrfinput_d01"
# GOES-16 ("GOES-East", subponto -75W) substitui o GOES-18 ("GOES-West", subponto -137W):
# o G18 tinha 0 pixels de boa qualidade (DQF_Overall==0) dentro do dominio (visao
# oblíqua demais no limbo do disco); o G16 tem ~11.8 mil pixels bons no bbox do
# dominio - cobertura de verdade, como esperado (GOES-East e o satelite certo pra
# Amazonia). Estrutura do arquivo e identica (mesmas dims/variaveis), entao nenhum
# outro modulo do pipeline precisou mudar - so esse caminho.
GOES_LVTP_PATH = DATA_INPUT_DIR / "goes" / "OR_ABI-L2-LVTPF-M6_G16_s20230011250208_e20230011259516_c20230011301501.nc"
INMET_ZIP_PATH = DATA_INPUT_DIR / "inmet" / "2023_dados_INMET.zip"

# Radiossondas "fixas": perfil vertical puro, sem lat/lon no arquivo.
# Nome do arquivo = <AAAAMMDDHH>-<codigo_OMM>.csv
RADIOSONDE_FIXED_CODES = [
    "82022", "82026", "82193", "82332", "82411", "82532", "82705", "82917",
]

# Radiossondas com deriva: já trazem lat/lon (por nível ou por registro GPS).
RADIOSONDE_DIR = DATA_INPUT_DIR / "radiosonde"
CAYENNE_PROFILE_PATH = RADIOSONDE_DIR / "2023011100-81405.csv"
RS_STM_GPX_PATH = RADIOSONDE_DIR / "RS-STM-GPX-2024-01-11-00Z.csv"

TARGET_HOUR_UTC = 0  # radiossondas e GOES-alvo são referentes às 00Z
TARGET_DATE_INMET = "2023/01/11"  # mesma data das radiossondas fixas (prefixo 2023011100)

# Tolerancia de colocacao GOES -> coluna da casca, em unidades de "pixel WRF" (DX/DY).
GOES_COLLOCATION_MAX_DIST_GRIDPTS = 1.0

# Controle de qualidade GOES: DQF_Overall == 0 é "good_quality_qf" (ver flag_meanings no .nc)
GOES_DQF_GOOD_VALUE = 0

# Decimacao espacial dos pixels GOES (nativo, 1 a cada N linhas/colunas da imagem)
# antes de virarem pontos: sem isso, um satelite com cobertura de verdade (GOES-16)
# gera ~12 mil pixels x ~65 niveis = quase 1 milhao de pontos, inviavel pra krigagem
# exata por nivel (estourou memoria - visto na pratica). A resolucao nativa do GOES
# (~2-4 km na visada obliqua daqui) e bem mais fina que a grade do WRF (8.1 km), entao
# reduzir a densidade nao perde informacao real, so redundancia de pixels vizinhos.
GOES_PIXEL_DECIMATION = 6

# Krigagem (interpolate_kriging.py): modelo de variograma (ajuste automatico de
# sill/range/nugget pelo pykrige) e numero minimo de observacoes por nivel para
# ajustar um variograma com alguma confianca - abaixo disso, fica so o background.
# "exponential" (decaimento suave) em vez de "spherical" (corte duro no alcance,
# que produzia efeito "olho de boi"/bolha em volta de estacoes isoladas).
KRIGING_VARIOGRAM_MODEL = "exponential"
KRIGING_MIN_POINTS = 4
# Krigagem em janela movel: usa so os N pontos mais proximos de cada celula da
# grade (em vez do sistema global com todos os pontos do nivel) - mantem o custo
# computacional previsivel mesmo quando uma fonte densa (GOES) traz centenas de
# pontos por nivel, e evita sistemas mal-condicionados por excesso de pontos.
KRIGING_N_CLOSEST_POINTS = 30

# Krigagem ANISOTROPICA: correlacao alongada na direcao do vento (background,
# ver build_casca.wind_angle_deg) em vez de igual em todas as direcoes -
# ataca o efeito "olho de boi" circular ao redor de estacoes isoladas.
# Convencao do pykrige (conferida empiricamente lendo
# pykrige.core._adjust_for_anisotropy e testando com dados sinteticos):
# anisotropy_angle e o angulo (graus, anti-horario a partir do Leste/+X) do
# eixo de MAIOR correlacao; anisotropy_scaling > 1 alonga esse eixo (1.0 =
# isotropico, igual a antes).
KRIGING_ANISOTROPY_SCALING = 4.0
