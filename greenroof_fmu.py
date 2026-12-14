"""
FMU de Co-Simulation (FMI 2.0) do telhado verde baseado no FASST.
Gerar com:  pythonfmu build -f greenroof_fmu.py fasst_adaptador.py fasst requirements.txt

Variaveis PROVISORIAS (docs/anexos-variaveis.md): valores iniciais = caso B do Grayling
(grama, areia SP de 2 m), para a FMU padrao reproduzir o teste de regressao.

Convencao de tempo (a do FASST): o mestre seta, antes de doStep(t, h), as entradas do FIM
do passo (t + h). As entradas setadas antes de exitInitializationMode sao as de t0.
O passo de comunicacao h tem que ser igual a `dt_passo`.
"""
import datetime
import os

from pythonfmu import Fmi2Causality, Fmi2Initial, Fmi2Slave, Fmi2Variability, Integer, Real

import fasst
from fasst.fasst_step import FasstParameters, LowVegetation, SoilLayer
from fasst_adaptador import FasstAdaptador

ENTRADAS = {   # nome: (valor inicial, descricao/unidade)
    "T_ar":   (291.45,   "Temperatura do ar [K]"),
    "UR":     (0.98,     "Umidade relativa [0-1]"),
    "G_sol":  (0.0,      "Radiacao solar global horizontal [W/m2]"),
    "L_ceu":  (413.8,    "Radiacao de onda longa do ceu [W/m2]"),
    "vento":  (3.3,      "Velocidade do vento [m/s]"),
    "chuva":  (0.0,      "Precipitacao liquida [kg/m2s]"),
    "p_atm":  (97600.0,  "Pressao atmosferica [Pa]"),
}
PARAMETROS = {
    "lat":      (44.7,    "Latitude [graus]"),
    "lon":      (-84.64,  "Longitude [graus]"),
    "elev":     (351.8,   "Elevacao [m]"),
    "fuso":     (-4.0,    "Defasagem da hora local em relacao ao UTC [h]"),
    "dt_passo": (3600.0,  "Passo do FASST = passo de comunicacao [s]"),
    "h_sub":    (2.0,     "Espessura do substrato [m]"),
}
PARAMETROS_INT = {
    "ano0":      (1992, "Ano do instante inicial (hora local)"),
    "dia0":      (259,  "Dia juliano do instante inicial"),
    "hora0":     (0,    "Hora do instante inicial"),
    "vegl_type": (2,    "Vegetacao baixa, tipo do FASST_defaultvegprop.inp (0 = sem)"),
    "soil_type": (6,    "Solo do substrato, tipo USCS do FASST_defaultlayerprop.inp"),
    "max_steps": (8784, "Numero maximo de passos da simulacao"),
}
SAIDAS = {
    "T_sub":   (291.09, "Temperatura da superficie do substrato [K]"),
    "theta":   (0.117,  "Umidade volumetrica da superficie do substrato [m3/m3]"),
    "LE":      (0.0,    "Fluxo de calor latente do solo, >0 = evaporacao [W/m2]"),
    "T_folha": (290.41, "Temperatura da vegetacao baixa [K]"),
    "n_nao_conv": (0.0, "Subpassos do FASST, neste passo, aceitos sem o Newton do perfil "
                        "convergir; > 0 = resultado do passo suspeito [-]"),
}
# fixos, como no fassti.inp do Grayling
FIXOS = dict(mgap=2, gwl=-1.0, frozen=100, mstflag=1, vitd_index=1, iheight=2.0,
             mflag=9999.0, open_ended=True)


class GreenRoofFMU(Fmi2Slave):
    author = "LST/PUCPR - UNIPAMPA"
    description = "Telhado verde (FASST em Python) para co-simulacao com o DOMUS"

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        for grupo, tipo, caus in ((ENTRADAS, Real, Fmi2Causality.input),
                                  (PARAMETROS, Real, Fmi2Causality.parameter),
                                  (PARAMETROS_INT, Integer, Fmi2Causality.parameter),
                                  (SAIDAS, Real, Fmi2Causality.output)):
            for nome, (v0, desc) in grupo.items():
                setattr(self, nome, v0)
                kw = dict(causality=caus, description=desc)
                if caus == Fmi2Causality.parameter:
                    kw["variability"] = Fmi2Variability.fixed
                if caus == Fmi2Causality.output:
                    kw["initial"] = Fmi2Initial.exact   # valor inicial conhecido -> modelDescription valido
                self.register_variable(tipo(nome, **kw))
        self.modelo = None

    def _entradas(self):
        return {nome: getattr(self, nome) for nome in ENTRADAS}

    def _saidas(self, s):
        for nome in SAIDAS:
            setattr(self, nome, s[nome])

    def exit_initialization_mode(self):
        # parametros e entradas de t0 ja foram definidos pelo mestre nesse ponto
        p = FasstParameters(
            lat=self.lat, lon=self.lon, elev=self.elev, timeoffset=self.fuso,
            timstep=self.dt_passo / 3600.0, max_steps=self.max_steps,
            layers=[SoilLayer(self.soil_type, self.h_sub)],
            low_veg=LowVegetation(self.vegl_type),
            tables_dir=os.path.join(os.path.dirname(fasst.__file__), "tabelas"), **FIXOS)
        inicio = (datetime.datetime(self.ano0, 1, 1)
                  + datetime.timedelta(days=self.dia0 - 1, hours=self.hora0))
        self.modelo = FasstAdaptador(p, inicio)
        self._saidas(self.modelo.passo(self.dt_passo, **self._entradas()))   # registro de t0

    def do_step(self, current_time, step_size):
        if abs(step_size - self.dt_passo) > 1e-6:
            return False        # o FASST foi montado com timstep = dt_passo
        self._saidas(self.modelo.passo(step_size, **self._entradas()))
        return True
