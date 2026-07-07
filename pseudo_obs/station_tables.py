"""Tabela de coordenadas das radiossondas 'fixas' (arquivos 2023011100-<codigo>.csv
que nao trazem lat/lon embutido).

Fonte: IGRA2 station list (NOAA/NCEI,
https://www.ncei.noaa.gov/pub/data/igra/igra2-station-list.txt), cruzada com o
arquivo 2023011100-81405.csv (Cayenne), que ja traz lat/lon e bateu exatamente
com o valor do IGRA2 (-52.3653, 4.8220) - usado como validacao da fonte.
"""

# codigo OMM -> (nome, lat, lon, altitude_m)
RADIOSONDE_FIXED_STATIONS = {
    "82022": ("Boa Vista",         2.8490, -60.6943,  83.5),
    "82026": ("Tirios",            2.2200, -55.9300, 325.0),
    "82193": ("Belem",            -1.3833, -48.4833,  16.0),
    "82332": ("Manaus",           -3.1500, -59.9833,  84.0),
    "82411": ("Tabatinga",        -4.2500, -69.9333,  81.0),
    "82532": ("Manicore",         -5.8167, -61.2833,  53.0),
    "82705": ("Cruzeiro do Sul",  -7.5833, -72.7667, 199.0),
    "82917": ("Rio Branco",       -9.8700, -67.9000, 193.0),
}

# arquivo com deriva (ja tem lat/lon proprio), listado aqui so para referencia/documentacao
RADIOSONDE_DRIFT_STATIONS = {
    "81405": ("Cayenne Matoury", 4.8222, -52.3653, 8.0),
}
