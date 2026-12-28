import os
import io
import re
import random
import sqlite3
from datetime import datetime
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import streamlit as st
import streamlit.components.v1 as components
from dotenv import load_dotenv

import rdkit.Chem as Chem
from rdkit.Chem import AllChem, Descriptors, Draw, QED, rdMolDescriptors

try:
    import cirpy
    HAS_CIRPY = True
except ImportError:
    HAS_CIRPY = False

# Suporte automático ao SDK novo (google-genai) ou legado (google-generativeai)
GENAI_MODE = None
try:
    from google import genai as genai_new
    GENAI_MODE = "new"
except ImportError:
    try:
        import google.generativeai as genai_old
        GENAI_MODE = "old"
    except ImportError:
        GENAI_MODE = None

# ==============================================================================
# 1. CONFIGURAÇÃO INICIAL (API KEY EXCLUSIVAMENTE VIA .env)
# ==============================================================================
load_dotenv()
GEMINI_API_KEY = (os.getenv("GEMINI_API_KEY") or "").strip()

st.set_page_config(page_title="Cognos Molecular AI - Simulador & Combinador", page_icon="🧬", layout="wide")


# ==============================================================================
# 2. DICIONÁRIO EXTENSO DE FÓRMULAS E MOLÉCULAS (72 COMPOSTOS EM 8 CATEGORIAS)
# ==============================================================================
CATALOGO_MOLECULAS: Dict[str, Dict[str, str]] = {
    # --- FÁRMACOS & ANALGÉSICOS ---
    "Aspirina (Ácido Acetilsalicílico)": {
        "formula": "C9H8O4", "smiles": "CC(=O)Oc1ccccc1C(=O)O",
        "categoria": "Fármacos", "descricao": "Anti-inflamatório e analgésico clássico derivado do ácido salicílico."
    },
    "Paracetamol (Acetaminofeno)": {
        "formula": "C8H9NO2", "smiles": "CC(=O)Nc1ccc(O)cc1",
        "categoria": "Fármacos", "descricao": "Analgésico e antipirético com grupo amida e fenol."
    },
    "Ibuprofeno": {
        "formula": "C13H18O2", "smiles": "CC(C)Cc1ccc(C(C)C(=O)O)cc1",
        "categoria": "Fármacos", "descricao": "Anti-inflamatório não esteroidal derivado do ácido propiônico."
    },
    "Naproxeno": {
        "formula": "C14H14O3", "smiles": "COc1ccc2cc([C@H](C)C(=O)O)ccc2c1",
        "categoria": "Fármacos", "descricao": "Anti-inflamatório com núcleo naftalênico."
    },
    "Diclofenaco": {
        "formula": "C14H11Cl2NO2", "smiles": "O=C(O)Cc1ccccc1Nc1c(Cl)cccc1Cl",
        "categoria": "Fármacos", "descricao": "Anti-inflamatório potente com dois átomos de cloro aromáticos."
    },
    "Dipirona (Forma Ácida)": {
        "formula": "C13H17N3O4S", "smiles": "Cc1c(N(C)CS(=O)(=O)O)c(=O)n(-c2ccccc2)n1C",
        "categoria": "Fármacos", "descricao": "Analgésico pirazolônico com grupo sulfônico."
    },
    "Penicilina G": {
        "formula": "C16H18N2O4S", "smiles": "CC1(C)S[C@@H]2[C@H](NC(=O)Cc3ccccc3)C(=O)N2[C@H]1C(=O)O",
        "categoria": "Fármacos", "descricao": "Antibiótico beta-lactâmico; possui anel de 4 membros naturalmente reativo."
    },
    "Amoxicilina": {
        "formula": "C16H19N3O5S", "smiles": "CC1(C)S[C@@H]2[C@H](NC(=O)[C@H](N)c3ccc(O)cc3)C(=O)N2[C@H]1C(=O)O",
        "categoria": "Fármacos", "descricao": "Antibiótico beta-lactâmico de amplo espectro."
    },
    "Diazepam": {
        "formula": "C16H13ClN2O", "smiles": "CN1C(=O)CN=C(c2ccccc2)c2cc(Cl)ccc21",
        "categoria": "Fármacos", "descricao": "Benzodiazepínico clássico com anel de 7 membros."
    },
    "Fluoxetina": {
        "formula": "C17H18F3NO", "smiles": "CNCCC(Oc1ccc(C(F)(F)F)cc1)c1ccccc1",
        "categoria": "Fármacos", "descricao": "Antidepressivo ISRS contendo grupo trifluorometil."
    },
    "Metformina": {
        "formula": "C4H11N5", "smiles": "CN(C)C(=N)NC(=N)N",
        "categoria": "Fármacos", "descricao": "Biguanida rica em nitrogênio usada no controle glicêmico."
    },
    "Omeprazol": {
        "formula": "C17H19N3O3S", "smiles": "COc1ccc2[nH]c(S(=O)Cc3ncc(C)c(OC)c3C)nc2c1",
        "categoria": "Fármacos", "descricao": "Inibidor da bomba de prótons com ponte sulfóxido."
    },
    "Morfina": {
        "formula": "C17H19NO3", "smiles": "CN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5",
        "categoria": "Fármacos", "descricao": "Alcaloide opioide policíclico rígido."
    },
    "Lidocaína": {
        "formula": "C14H22N2O", "smiles": "CCN(CC)CC(=O)Nc1c(C)cccc1C",
        "categoria": "Fármacos", "descricao": "Anestésico local amino-amida."
    },

    # --- NEUROTRANSMISSORES & HORMÔNIOS ---
    "Dopamina": {
        "formula": "C8H11NO2", "smiles": "NCCc1ccc(O)c(O)c1",
        "categoria": "Neurotransmissores & Hormônios", "descricao": "Catecolamina associada a motivação e recompensa."
    },
    "Serotonina": {
        "formula": "C10H12N2O", "smiles": "NCCc1c[nH]c2ccc(O)cc12",
        "categoria": "Neurotransmissores & Hormônios", "descricao": "Indolamina reguladora de humor e sono."
    },
    "Adrenalina (Epinefrina)": {
        "formula": "C9H13NO3", "smiles": "CNC[C@H](O)c1ccc(O)c(O)c1",
        "categoria": "Neurotransmissores & Hormônios", "descricao": "Hormônio e neurotransmissor de resposta rápida."
    },
    "Noradrenalina": {
        "formula": "C8H11NO3", "smiles": "NC[C@H](O)c1ccc(O)c(O)c1",
        "categoria": "Neurotransmissores & Hormônios", "descricao": "Catecolamina precursora da adrenalina."
    },
    "Melatonina": {
        "formula": "C13H16N2O2", "smiles": "COc1ccc2[nH]cc(CCNC(C)=O)c2c1",
        "categoria": "Neurotransmissores & Hormônios", "descricao": "Hormônio indolamínico do ciclo circadiano."
    },
    "GABA (Ácido Gama-Aminobutírico)": {
        "formula": "C4H9NO2", "smiles": "NCCCC(=O)O",
        "categoria": "Neurotransmissores & Hormônios", "descricao": "Principal neurotransmissor inibitório do SNC."
    },
    "Histamina": {
        "formula": "C5H9N3", "smiles": "NCCc1c[nH]cn1",
        "categoria": "Neurotransmissores & Hormônios", "descricao": "Amina biogênica com anel imidazol."
    },
    "Acetilcolina (Cátion)": {
        "formula": "C7H16NO2+", "smiles": "CC(=O)OCC[N+](C)(C)C",
        "categoria": "Neurotransmissores & Hormônios", "descricao": "Éster de amônio quaternário fundamental em sinapses."
    },
    "Testosterona": {
        "formula": "C19H28O2", "smiles": "C[C@]12CC[C@H]3[C@@H](CCC4=CC(=O)CC[C@@]43C)[C@@H]1CC[C@@H]2O",
        "categoria": "Neurotransmissores & Hormônios", "descricao": "Hormônio esteroide androgênico tetracíclico."
    },
    "Estradiol": {
        "formula": "C18H24O2", "smiles": "C[C@]12CC[C@H]3[C@@H](CCc4cc(O)ccc43)[C@@H]1CC[C@@H]2O",
        "categoria": "Neurotransmissores & Hormônios", "descricao": "Hormônio esteroide com anel A aromático fenólico."
    },
    "Cortisol": {
        "formula": "C21H30O5", "smiles": "C[C@]12CCC(=O)C=C1CC[C@@H]3[C@@H]2[C@@H](O)C[C@]4(C)[C@H]3CC[C@]4(O)C(=O)CO",
        "categoria": "Neurotransmissores & Hormônios", "descricao": "Glicocorticoide esteroide envolvido na resposta ao estresse."
    },

    # --- AMINOÁCIDOS & BLOCOS BIOLÓGICOS ---
    "Glicina": {
        "formula": "C2H5NO2", "smiles": "NCC(=O)O",
        "categoria": "Aminoácidos & Blocos Bio", "descricao": "Aminoácido mais simples e aquiral."
    },
    "L-Alanina": {
        "formula": "C3H7NO2", "smiles": "C[C@H](N)C(=O)O",
        "categoria": "Aminoácidos & Blocos Bio", "descricao": "Aminoácido alifático apolar."
    },
    "L-Triptofano": {
        "formula": "C11H12N2O2", "smiles": "N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O",
        "categoria": "Aminoácidos & Blocos Bio", "descricao": "Aminoácido essencial precursor da serotonina."
    },
    "L-Tirosina": {
        "formula": "C9H11NO3", "smiles": "N[C@@H](Cc1ccc(O)cc1)C(=O)O",
        "categoria": "Aminoácidos & Blocos Bio", "descricao": "Aminoácido fenólico precursor da dopamina."
    },
    "L-Cisteína": {
        "formula": "C3H7NO2S", "smiles": "N[C@@H](CS)C(=O)O",
        "categoria": "Aminoácidos & Blocos Bio", "descricao": "Aminoácido tiol capaz de formar pontes dissulfeto."
    },
    "Ácido Glutâmico": {
        "formula": "C5H9NO4", "smiles": "N[C@@H](CCC(=O)O)C(=O)O",
        "categoria": "Aminoácidos & Blocos Bio", "descricao": "Aminoácido dicarboxílico e neurotransmissor excitatório."
    },
    "L-Arginina": {
        "formula": "C6H14N4O2", "smiles": "N=C(N)NCCC[C@H](N)C(=O)O",
        "categoria": "Aminoácidos & Blocos Bio", "descricao": "Aminoácido básico com grupo guanidino."
    },
    "Adenina": {
        "formula": "C5H5N5", "smiles": "Nc1ncnc2[nH]cnc12",
        "categoria": "Aminoácidos & Blocos Bio", "descricao": "Base nitrogenada púrica do DNA, RNA e ATP."
    },
    "D-Glicose": {
        "formula": "C6H12O6", "smiles": "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O",
        "categoria": "Aminoácidos & Blocos Bio", "descricao": "Monossacarídeo hexose essencial no metabolismo energético."
    },
    "D-Frutose": {
        "formula": "C6H12O6", "smiles": "OC[C@]1(O)OC[C@@H](O)[C@@H](O)[C@@H]1O",
        "categoria": "Aminoácidos & Blocos Bio", "descricao": "Ceto-hexose natural das frutas."
    },
    "Sacarose": {
        "formula": "C12H22O11", "smiles": "OC[C@H]1O[C@](CO)(O[C@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)[C@@H](O)[C@@H]1O",
        "categoria": "Aminoácidos & Blocos Bio", "descricao": "Dissacarídeo formado por glicose e frutose."
    },

    # --- VITAMINAS, ÁCIDOS & COFATORES ---
    "Vitamina C (Ácido Ascórbico)": {
        "formula": "C6H8O6", "smiles": "O=C1O[C@H]([C@@H](O)CO)C(O)=C1O",
        "categoria": "Vitaminas & Cofatores", "descricao": "Antioxidante hidrossolúvel com lactona enodiol."
    },
    "Vitamina B3 (Niacina)": {
        "formula": "C6H5NO2", "smiles": "O=C(O)c1cccnc1",
        "categoria": "Vitaminas & Cofatores", "descricao": "Ácido nicotínico, precursor de NAD+/NADP+."
    },
    "Nicotinamida": {
        "formula": "C6H6N2O", "smiles": "NC(=O)c1cccnc1",
        "categoria": "Vitaminas & Cofatores", "descricao": "Forma amida da vitamina B3."
    },
    "Vitamina B6 (Piridoxina)": {
        "formula": "C8H11NO3", "smiles": "Cc1ncc(CO)c(CO)c1O",
        "categoria": "Vitaminas & Cofatores", "descricao": "Cofator essencial do metabolismo de aminoácidos."
    },
    "Vitamina A (Retinol)": {
        "formula": "C20H30O", "smiles": "CC1=C(/C=C/C(C)=C/C=C/C(C)=C/CO)C(C)(C)CCC1",
        "categoria": "Vitaminas & Cofatores", "descricao": "Diterpeno lipossolúvel com cadeia poliênica conjugada."
    },
    "Gluconolactona": {
        "formula": "C6H10O6", "smiles": "O=C1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O",
        "categoria": "Vitaminas & Cofatores", "descricao": "Polihidroxiácido cíclico (delta-lactona)."
    },
    "Ácido Cítrico": {
        "formula": "C6H8O7", "smiles": "O=C(O)CC(O)(C(=O)O)CC(=O)O",
        "categoria": "Vitaminas & Cofatores", "descricao": "Ácido tricarboxílico central no ciclo de Krebs."
    },
    "Ácido Lático": {
        "formula": "C3H6O3", "smiles": "CC(O)C(=O)O",
        "categoria": "Vitaminas & Cofatores", "descricao": "Alfa-hidroxiácido gerado na fermentação lática."
    },
    "Ácido Salicílico": {
        "formula": "C7H6O3", "smiles": "O=C(O)c1ccccc1O",
        "categoria": "Vitaminas & Cofatores", "descricao": "Ácido fenólico precursor da aspirina."
    },

    # --- BIOATIVOS, ALCALOIDES & AROMAS ---
    "Cafeína": {
        "formula": "C8H10N4O2", "smiles": "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
        "categoria": "Bioativos & Aromas", "descricao": "Metilxantina estimulante do café e chás."
    },
    "Teobromina": {
        "formula": "C7H8N4O2", "smiles": "Cn1cnc2c1c(=O)[nH]c(=O)n2C",
        "categoria": "Bioativos & Aromas", "descricao": "Alcaloide xantínico predominante no cacau."
    },
    "Nicotina": {
        "formula": "C10H14N2", "smiles": "CN1CCC[C@H]1c2cccnc2",
        "categoria": "Bioativos & Aromas", "descricao": "Alcaloide piridino-pirrolidínico."
    },
    "Vanilina": {
        "formula": "C8H8O3", "smiles": "COc1cc(C=O)ccc1O",
        "categoria": "Bioativos & Aromas", "descricao": "Aldeído fenólico responsável pelo aroma da baunilha."
    },
    "Mentol": {
        "formula": "C10H20O", "smiles": "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O",
        "categoria": "Bioativos & Aromas", "descricao": "Monoterpeno cíclico de efeito refrescante."
    },
    "Limoneno": {
        "formula": "C10H16", "smiles": "CC1=CC[C@H](C(=C)C)CC1",
        "categoria": "Bioativos & Aromas", "descricao": "Terpeno aromático presente em cascas cítricas."
    },
    "Capsaicina": {
        "formula": "C18H27NO3", "smiles": "COc1cc(CNC(=O)CCCC/C=C/C(C)C)ccc1O",
        "categoria": "Bioativos & Aromas", "descricao": "Composto pungente das pimentas."
    },
    "Resveratrol": {
        "formula": "C14H12O3", "smiles": "Oc1ccc(/C=C/c2cc(O)cc(O)c2)cc1",
        "categoria": "Bioativos & Aromas", "descricao": "Estilbenoide antioxidante encontrado em uvas."
    },
    "Curcumina": {
        "formula": "C21H20O6", "smiles": "COc1cc(/C=C/C(=O)CC(=O)/C=C/c2ccc(O)c(OC)c2)ccc1O",
        "categoria": "Bioativos & Aromas", "descricao": "Polifenol pigmento da cúrcuma."
    },
    "Quercetina": {
        "formula": "C15H10O7", "smiles": "O=c1c(O)c(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12",
        "categoria": "Bioativos & Aromas", "descricao": "Flavonoide polifenólico antioxidante."
    },

    # --- ORGÂNICOS & AROMÁTICOS CLÁSSICOS ---
    "Benzeno": {
        "formula": "C6H6", "smiles": "c1ccccc1",
        "categoria": "Orgânicos & Aromáticos", "descricao": "Anel aromático fundamental de altíssima estabilidade ressonante."
    },
    "Tolueno": {
        "formula": "C7H8", "smiles": "Cc1ccccc1",
        "categoria": "Orgânicos & Aromáticos", "descricao": "Metilbenzeno, solvente aromático clássico."
    },
    "Fenol": {
        "formula": "C6H6O", "smiles": "Oc1ccccc1",
        "categoria": "Orgânicos & Aromáticos", "descricao": "Hidroxibenzeno, bloco versátil para síntese."
    },
    "Anilina": {
        "formula": "C6H7N", "smiles": "Nc1ccccc1",
        "categoria": "Orgânicos & Aromáticos", "descricao": "Amina aromática primária."
    },
    "Naftaleno": {
        "formula": "C10H8", "smiles": "c1ccc2ccccc2c1",
        "categoria": "Orgânicos & Aromáticos", "descricao": "Hidrocarboneto aromático bicíclico fundido."
    },
    "Piridina": {
        "formula": "C5H5N", "smiles": "c1ccncc1",
        "categoria": "Orgânicos & Aromáticos", "descricao": "Heterociclo aromático nitrogenado."
    },
    "Indol": {
        "formula": "C8H7N", "smiles": "c1ccc2[nH]ccc2c1",
        "categoria": "Orgânicos & Aromáticos", "descricao": "Núcleo bicíclico presente em triptofano e alcaloides."
    },
    "Tiofeno": {
        "formula": "C4H4S", "smiles": "c1ccsc1",
        "categoria": "Orgânicos & Aromáticos", "descricao": "Heterociclo aromático de 5 membros com enxofre."
    },
    "Estireno": {
        "formula": "C8H8", "smiles": "C=Cc1ccccc1",
        "categoria": "Orgânicos & Aromáticos", "descricao": "Monômero vinilbenzeno do poliestireno."
    },
    "Bisfenol A": {
        "formula": "C15H16O2", "smiles": "CC(C)(c1ccc(O)cc1)c1ccc(O)cc1",
        "categoria": "Orgânicos & Aromáticos", "descricao": "Monômero difenólico de policarbonatos."
    },

    # --- SOLVENTES, GASES & INORGÂNICOS SIMPLES ---
    "Água": {
        "formula": "H2O", "smiles": "O",
        "categoria": "Solventes & Simples", "descricao": "Solvente universal polar."
    },
    "Etanol": {
        "formula": "C2H6O", "smiles": "CCO",
        "categoria": "Solventes & Simples", "descricao": "Álcool etílico comum."
    },
    "Ácido Acético": {
        "formula": "C2H4O2", "smiles": "CC(=O)O",
        "categoria": "Solventes & Simples", "descricao": "Ácido carboxílico do vinagre."
    },
    "Acetona": {
        "formula": "C3H6O", "smiles": "CC(=O)C",
        "categoria": "Solventes & Simples", "descricao": "Cetona mais simples e solvente polar aprótico."
    },
    "Ureia": {
        "formula": "CH4N2O", "smiles": "NC(N)=O",
        "categoria": "Solventes & Simples", "descricao": "Diamida carbônica altamente solúvel."
    },
    "DMSO (Dimetilsulfóxido)": {
        "formula": "C2H6OS", "smiles": "CS(C)=O",
        "categoria": "Solventes & Simples", "descricao": "Solvente organossulfurado polar aprótico."
    },

    # --- REATIVOS, TENSIONADOS & ENERGÉTICOS (ÓTIMOS PARA TESTAR ESTABILIDADE) ---
    "Peróxido de Hidrogênio": {
        "formula": "H2O2", "smiles": "OO",
        "categoria": "Reativos & Energéticos", "descricao": "Ligação O-O fraca (~34 kcal/mol), forte oxidante."
    },
    "Óxido de Etileno (Epóxido)": {
        "formula": "C2H4O", "smiles": "C1CO1",
        "categoria": "Reativos & Energéticos", "descricao": "Anel de 3 membros com elevada tensão angular."
    },
    "TNT (Trinitrotolueno)": {
        "formula": "C7H5N3O6", "smiles": "Cc1c([N+](=O)[O-])cc([N+](=O)[O-])cc1[N+](=O)[O-]",
        "categoria": "Reativos & Energéticos", "descricao": "Composto polinitro aromático de alto conteúdo energético."
    },
    "Nitroglicerina": {
        "formula": "C3H5N3O9", "smiles": "O=[N+]([O-])OCC(CO[N+](=O)[O-])O[N+](=O)[O-]",
        "categoria": "Reativos & Energéticos", "descricao": "Éster trinitrato altamente sensível à decomposição exotérmica."
    },
    "Ciclopropeno": {
        "formula": "C3H4", "smiles": "C1=CC1",
        "categoria": "Reativos & Energéticos", "descricao": "Anel insaturado de 3 membros com tensão angular extrema (~54 kcal/mol)."
    },
}

# Pontes funcionais (Linkers) para o Combinador Molecular
PONTES_FUNCIONAIS: Dict[str, Dict] = {
    "Ligação Direta Simples (A—B)": {"smiles": None, "bond": Chem.BondType.SINGLE, "desc": "Une diretamente dois átomos com H disponível."},
    "Ligação Direta Dupla (A=B)": {"smiles": None, "bond": Chem.BondType.DOUBLE, "desc": "Cria dupla ligação (requer >=2 H livres em cada átomo; maior rigidez)."},
    "Ponte Metileno (-CH2-)": {"smiles": "C", "in_idx": 0, "out_idx": 0, "desc": "Espaçador flexível alifático de 1 carbono."},
    "Ponte Etileno (-CH2-CH2-)": {"smiles": "CC", "in_idx": 0, "out_idx": 1, "desc": "Espaçador flexível de 2 carbonos que reduz choque estérico."},
    "Ponte Éter (-O-)": {"smiles": "O", "in_idx": 0, "out_idx": 0, "desc": "Ponte estável de oxigênio (comum em fármacos)."},
    "Ponte Amida (-C(=O)NH-)": {"smiles": "C(=O)N", "in_idx": 0, "out_idx": 2, "desc": "Ligação peptídica robusta e estável em meio fisiológico."},
    "Ponte Éster (-C(=O)O-)": {"smiles": "C(=O)O", "in_idx": 0, "out_idx": 2, "desc": "Ligação éster (estável, porém hidrolisável por enzimas/pH extremo)."},
    "Ponte Dissulfeto (-S-S-)": {"smiles": "SS", "in_idx": 0, "out_idx": 1, "desc": "Ponte reversível sensível a ambientes redutores."},
    "Ponte Ciclopropano (Anel Tensionado)": {"smiles": "C1CC1", "in_idx": 0, "out_idx": 1, "desc": "Espaçador rígido de 3 membros com tensão angular."},
    "Ponte Azo (-N=N- | Reativa)": {"smiles": "N=N", "in_idx": 0, "out_idx": 1, "desc": "Ponte cromófora/fotossensível; pode liberar N2 sob calor."},
    "Ponte Peróxido (-O-O- | Instável)": {"smiles": "OO", "in_idx": 0, "out_idx": 1, "desc": "Ligação O-O fraca; tende à clivagem homolítica radicalar."},
    "Ponte Trióxido (-O-O-O- | Muito Instável)": {"smiles": "OOO", "in_idx": 0, "out_idx": 2, "desc": "Cadeia de 3 oxigênios extremamente lábil e propensa a decomposição."},
}


# ==============================================================================
# 3. BANCO DE DADOS SQLITE (MODO WAL + MIGRAÇÃO AUTOMÁTICA)
# ==============================================================================
class DatabaseManager:
    def __init__(self, db_name: str = "moleculas.db"):
        self.conn = sqlite3.connect(db_name, check_same_thread=False)
        self.create_table()

    def create_table(self):
        cursor = self.conn.cursor()
        cursor.execute("PRAGMA journal_mode=WAL;")
        cursor.execute("""
            CREATE TABLE IF NOT EXISTS library (
                id INTEGER PRIMARY KEY AUTOINCREMENT,
                name TEXT,
                smiles TEXT,
                formula TEXT,
                stability_status TEXT DEFAULT '',
                stability_score INTEGER DEFAULT -1,
                origin TEXT DEFAULT 'Manual',
                created_at TEXT
            )
        """)
        # Migração segura caso o banco já exista da versão anterior
        cursor.execute("PRAGMA table_info(library)")
        existing_cols = {row[1] for row in cursor.fetchall()}
        migrations = [
            ("stability_status", "TEXT DEFAULT ''"),
            ("stability_score", "INTEGER DEFAULT -1"),
            ("origin", "TEXT DEFAULT 'Manual'"),
        ]
        for col, col_def in migrations:
            if col not in existing_cols:
                cursor.execute(f"ALTER TABLE library ADD COLUMN {col} {col_def}")
        self.conn.commit()

    def save_molecule(
        self,
        name: str,
        smiles: str,
        formula: str,
        stability_status: str = "",
        stability_score: int = -1,
        origin: str = "Manual",
    ) -> bool:
        try:
            cursor = self.conn.cursor()
            date_now = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
            cursor.execute(
                """
                INSERT INTO library (name, smiles, formula, stability_status, stability_score, origin, created_at)
                VALUES (?, ?, ?, ?, ?, ?, ?)
                """,
                (name, smiles, formula, stability_status, int(stability_score), origin, date_now),
            )
            self.conn.commit()
            return True
        except Exception as e:
            st.error(f"Erro ao salvar no BD: {e}")
            return False

    def get_all_molecules(self) -> pd.DataFrame:
        return pd.read_sql_query("SELECT * FROM library ORDER BY id DESC", self.conn)


# ==============================================================================
# 4. INTELIGÊNCIA ARTIFICIAL (GEMINI VIA .env)
# ==============================================================================
class GeminiService:
    def __init__(self, api_key: str):
        self.api_key = api_key
        self.enabled = bool(api_key) and (GENAI_MODE is not None)
        self.client = None
        self.model = None
        if self.enabled:
            if GENAI_MODE == "new":
                self.client = genai_new.Client(api_key=api_key)
            else:
                genai_old.configure(api_key=api_key)
                self.model = genai_old.GenerativeModel("gemini-2.5-flash")

    def _ask(self, prompt: str) -> Optional[str]:
        if not self.enabled:
            return None
        try:
            if GENAI_MODE == "new":
                resp = self.client.models.generate_content(model="gemini-2.5-flash", contents=prompt)
                return (resp.text or "").strip()
            resp = self.model.generate_content(prompt)
            return (resp.text or "").strip()
        except Exception:
            return None

    def get_smiles_from_text(self, text: str) -> Optional[str]:
        out = self._ask(
            f"Tarefa: Converter nome/descrição química em SMILES válido. Entrada: '{text}'. "
            "Retorne APENAS a string SMILES pura. Se não souber, retorne INVALID."
        )
        return out.replace("`", "").strip() if out else None

    def generate_name_for_structure(self, smiles: str) -> str:
        if not self.enabled:
            return "Composto Teórico"
        out = self._ask(
            f"Atue como um químico orgânico sênior. Analise este SMILES: '{smiles}'. "
            "1. Se for uma molécula real conhecida, dê o nome comum em Português. "
            "2. Se for fictícia/combinada, crie um nome científico plausível (estilo IUPAC simplificado em Português). "
            "Responda APENAS com o nome."
        )
        return out.replace("**", "").strip() if out else "Composto Teórico"

    def explain_stability_deeply(self, smiles: str, sim_report: dict, parents_info: str = "") -> str:
        if not self.enabled:
            return ""
        prompt = (
            f"Atue como um químico computacional. Analise esta molécula fictícia/combinada:\n"
            f"- SMILES: {smiles}\n"
            f"- Fórmula: {sim_report.get('formula')}\n"
            f"- Origem: {parents_info or 'Entrada direta'}\n"
            f"- Veredito RDKit/UFF: {sim_report.get('status')} (Score {sim_report.get('score')}/100)\n"
            f"- Alertas detectados: {'; '.join(sim_report.get('alertas_instabilidade', [])) or 'Nenhum'}\n"
            f"- Pontos positivos: {'; '.join(sim_report.get('fatores_positivos', [])) or 'Nenhum'}\n"
            f"- Energia de tensão UFF por átomo: {sim_report.get('metricas', {}).get('uff_por_atomo', 'N/A')} kcal/mol\n\n"
            "Explique em português claro (em 2 parágrafos curtos e objetivos): "
            "1) Por que essa estrutura tenderia a ser estável, metaestável ou instável no mundo real (termodinâmica, cinética, hidrólise ou tensão estérica). "
            "2) Que tipo de modificação estrutural simples poderia estabilizá-la (ou o que tornaria sua síntese desafiadora). "
            "Não forneça procedimentos de síntese perigosa."
        )
        return self._ask(prompt) or ""


# ==============================================================================
# 5. FÁBRICA E RESOLVER DE MOLÉCULAS
# ==============================================================================
class MoleculeFactory:
    @staticmethod
    def create_mol(input_str: str, is_smiles: bool = True):
        if not is_smiles or not input_str:
            return None
        strategies = [
            lambda s: Chem.MolFromSmiles(s),
            lambda s: Chem.MolFromSmiles(s, sanitize=False),
            lambda s: MoleculeFactory._clean_parse(s, fix_elements=True),
            lambda s: MoleculeFactory._clean_parse(s, fix_elements=True, fix_aromaticity=True),
            lambda s: MoleculeFactory._clean_parse(s, fix_elements=True, fix_aromaticity=True, remove_rings=True),
        ]
        for strategy in strategies:
            try:
                mol = strategy(input_str)
                if mol:
                    try:
                        mol.UpdatePropertyCache(strict=False)
                    except Exception:
                        pass
                    return mol
            except Exception:
                continue
        return None

    @staticmethod
    def _clean_parse(smiles: str, fix_elements=False, fix_aromaticity=False, remove_rings=False):
        s = smiles
        if remove_rings:
            s = re.sub(r"\d+", "", s)
        if fix_aromaticity:
            s = s.upper().replace("CL", "Cl").replace("BR", "Br").replace("NA", "Na")
        if fix_elements:
            for bad in ["M", "R", "X", "Z", "J", "Q", "A", "D", "E", "G", "L", "T"]:
                s = re.sub(fr"\b{bad}\b", "*", s)
                s = s.replace(f"={bad}", "=*").replace(f"#{bad}", "#*").replace(f"({bad})", "(*)")
        return Chem.MolFromSmiles(s, sanitize=False)


class ChemicalResolver:
    def __init__(self, gemini_service: GeminiService):
        self.gemini = gemini_service

    def resolve(self, input_type: str, value: str):
        smiles = None
        suggested_name = None
        val_clean = value.strip()

        # Busca direta no dicionário local antes de ir à internet
        if input_type == "Nome / Descrição":
            for nome, info in CATALOGO_MOLECULAS.items():
                if val_clean.lower() == nome.lower() or val_clean.lower() in nome.lower():
                    smiles = info["smiles"]
                    suggested_name = nome
                    break
            if not smiles and HAS_CIRPY:
                try:
                    smiles = cirpy.resolve(val_clean, "smiles")
                except Exception:
                    pass
            if not smiles:
                smiles = self.gemini.get_smiles_from_text(val_clean)
        elif input_type == "SMILES (Raw)":
            smiles = val_clean
        elif input_type == "CAS Number" and HAS_CIRPY:
            try:
                smiles = cirpy.resolve(val_clean, "smiles")
            except Exception:
                pass

        if not smiles or "INVALID" in smiles:
            return None, None, None

        mol = MoleculeFactory.create_mol(smiles, is_smiles=True)
        if mol and not suggested_name:
            if HAS_CIRPY:
                try:
                    names = cirpy.resolve(smiles, "names")
                    if names:
                        suggested_name = names[0] if isinstance(names, list) else str(names)
                except Exception:
                    pass
            if not suggested_name:
                suggested_name = self.gemini.generate_name_for_structure(smiles)

        return mol, smiles, suggested_name or "Estrutura Desconhecida"


# ==============================================================================
# 6. COMBINADOR MOLECULAR (GERAÇÃO DE MOLÉCULAS FICTÍCIAS)
# ==============================================================================
class MoleculeCombiner:
    """Combina duas moléculas reais ou fictícias para gerar novas estruturas teóricas."""

    @staticmethod
    def _candidate_atoms(mol: Chem.Mol, min_hs: int = 1, prefer_carbon: bool = True) -> List[int]:
        """Retorna índices de átomos com hidrogênios disponíveis para formar nova ligação."""
        primarios = []
        secundarios = []
        for atom in mol.GetAtoms():
            if atom.GetTotalNumHs() >= min_hs and atom.GetAtomicNum() in {6, 7, 8, 15, 16}:
                if prefer_carbon and atom.GetAtomicNum() == 6:
                    primarios.append(atom.GetIdx())
                else:
                    secundarios.append(atom.GetIdx())
        return primarios + secundarios

    @staticmethod
    def _fragment_biggest_half(mol: Chem.Mol, rng: random.Random) -> Tuple[Chem.Mol, int]:
        """
        Quebra uma ligação simples não-cíclica (se houver) e retorna o fragmento maior
        junto com o índice do átomo recém-cortado.
        """
        breakable = [
            b.GetIdx()
            for b in mol.GetBonds()
            if (not b.IsInRing())
            and b.GetBondType() == Chem.BondType.SINGLE
            and b.GetBeginAtom().GetAtomicNum() > 1
            and b.GetEndAtom().GetAtomicNum() > 1
        ]
        if not breakable:
            cands = MoleculeCombiner._candidate_atoms(mol, min_hs=1)
            attach = rng.choice(cands) if cands else 0
            return Chem.Mol(mol), attach

        bond_idx = rng.choice(breakable)
        bond = mol.GetBondWithIdx(bond_idx)
        a1, a2 = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()

        rw = Chem.RWMol(mol)
        rw.GetAtomWithIdx(a1).SetIntProp("_cut_point", 1)
        rw.GetAtomWithIdx(a2).SetIntProp("_cut_point", 1)
        rw.RemoveBond(a1, a2)

        frags = list(Chem.GetMolFrags(rw.GetMol(), asMols=True, sanitizeFrags=False))
        # Escolhe o fragmento com mais átomos pesados (ou um dos dois se forem parecidos)
        frags.sort(key=lambda m: m.GetNumHeavyAtoms(), reverse=True)
        escolhido = frags[0]
        try:
            Chem.SanitizeMol(escolhido)
        except Exception:
            escolhido.UpdatePropertyCache(strict=False)

        attach_idx = 0
        for atom in escolhido.GetAtoms():
            if atom.HasProp("_cut_point") and atom.GetTotalNumHs() >= 1:
                attach_idx = atom.GetIdx()
                break
        else:
            cands = MoleculeCombiner._candidate_atoms(escolhido, min_hs=1)
            if cands:
                attach_idx = rng.choice(cands)
        return escolhido, attach_idx

    @classmethod
    def combine(
        cls,
        smiles_a: str,
        smiles_b: str,
        nome_a: str,
        nome_b: str,
        estrategia: str,
        ponte_nome: str = "Ligação Direta Simples (A—B)",
        seed: Optional[int] = None,
    ) -> Tuple[Optional[Chem.Mol], str, str, str]:
        """
        Retorna (mol_combinada, smiles_combinado, nome_ficticio, log_operacao).
        """
        rng = random.Random(seed)
        mol_a = Chem.MolFromSmiles(smiles_a)
        mol_b = Chem.MolFromSmiles(smiles_b)
        if mol_a is None or mol_b is None:
            return None, "", "", "Uma das moléculas de entrada não pôde ser interpretada pelo RDKit."

        # Remove estereoquímica ambígua local antes de acoplar
        mol_a = Chem.RemoveHs(mol_a)
        mol_b = Chem.RemoveHs(mol_b)

        # --- ESTRATÉGIA 4: EXPERIMENTAL / FORÇADO (PROPOSITALMENTE ARRISCADA) ---
        if estrategia == "Experimental / Forçado (Teste de Limite)":
            modo_caos = rng.choice(["hipervalente", "trioxido_duplo", "ligacao_tripla_forcada"])
            if modo_caos == "hipervalente":
                # Força ligação em átomos já saturados (sem H livre) para testar violação de valência
                sat_a = [a.GetIdx() for a in mol_a.GetAtoms() if a.GetTotalNumHs() == 0]
                sat_b = [a.GetIdx() for a in mol_b.GetAtoms() if a.GetTotalNumHs() == 0]
                ia = rng.choice(sat_a) if sat_a else 0
                ib = rng.choice(sat_b) if sat_b else 0
                combo = Chem.CombineMols(mol_a, mol_b)
                rw = Chem.RWMol(combo)
                rw.AddBond(ia, mol_a.GetNumAtoms() + ib, Chem.BondType.DOUBLE)
                mol_res = rw.GetMol()
                smi_res = Chem.MolToSmiles(mol_res)
                nome_fict = f"Hiper-{nome_a.split()[0][:6]}{nome_b.split()[0][:6]}eno (Teórico)"
                log = f"Ligação dupla forçada entre átomos já saturados (idx {ia} de A e {ib} de B) para teste de valência."
                return mol_res, smi_res, nome_fict, log

            elif modo_caos == "trioxido_duplo":
                ponte_nome = "Ponte Trióxido (-O-O-O- | Muito Instável)"
                estrategia = "Ponte Funcional (Linker)"
            else:
                # Ligação tripla forçada em dois átomos escolhidos ao acaso
                ia = rng.randrange(mol_a.GetNumAtoms())
                ib = rng.randrange(mol_b.GetNumAtoms())
                combo = Chem.CombineMols(mol_a, mol_b)
                rw = Chem.RWMol(combo)
                rw.AddBond(ia, mol_a.GetNumAtoms() + ib, Chem.BondType.TRIPLE)
                mol_res = rw.GetMol()
                smi_res = Chem.MolToSmiles(mol_res)
                nome_fict = f"Tenso-{nome_a.split()[0][:6]}{nome_b.split()[0][:6]}ino (Teórico)"
                log = f"Ligação tripla experimental forçada entre átomo {ia} de A e {ib} de B."
                return mol_res, smi_res, nome_fict, log

        # --- ESTRATÉGIA 3: HIBRIDIZAÇÃO (CORTE E COSTURA DE FRAGMENTOS) ---
        if estrategia == "Hibridização (Corte e Costura)":
            frag_a, idx_a = cls._fragment_biggest_half(mol_a, rng)
            frag_b, idx_b = cls._fragment_biggest_half(mol_b, rng)
            combo = Chem.CombineMols(frag_a, frag_b)
            rw = Chem.RWMol(combo)
            rw.AddBond(idx_a, frag_a.GetNumAtoms() + idx_b, Chem.BondType.SINGLE)
            mol_res = rw.GetMol()
            try:
                Chem.SanitizeMol(mol_res)
            except Exception:
                mol_res.UpdatePropertyCache(strict=False)
            smi_res = Chem.MolToSmiles(mol_res)
            p1 = re.sub(r"[^A-Za-zÀ-ÿ]", "", nome_a.split()[0])[:5]
            p2 = re.sub(r"[^A-Za-zÀ-ÿ]", "", nome_b.split()[0])[-5:].lower()
            nome_fict = f"{p1}{p2}ina (Híbrido)"
            log = (
                f"Fragmento principal de '{nome_a}' ({frag_a.GetNumHeavyAtoms()} átomos pesados) fundido "
                f"ao fragmento principal de '{nome_b}' ({frag_b.GetNumHeavyAtoms()} átomos pesados)."
            )
            return mol_res, smi_res, nome_fict, log

        # --- ESTRATÉGIAS 1 & 2: ACOPLAMENTO DIRETO OU PONTE FUNCIONAL ---
        ponte = PONTES_FUNCIONAIS.get(ponte_nome, PONTES_FUNCIONAIS["Ligação Direta Simples (A—B)"])
        min_hs_needed = 2 if ponte.get("bond") == Chem.BondType.DOUBLE else 1

        cands_a = cls._candidate_atoms(mol_a, min_hs=min_hs_needed)
        cands_b = cls._candidate_atoms(mol_b, min_hs=min_hs_needed)
        if not cands_a:
            cands_a = cls._candidate_atoms(mol_a, min_hs=1) or [0]
        if not cands_b:
            cands_b = cls._candidate_atoms(mol_b, min_hs=1) or [0]

        idx_a = rng.choice(cands_a)
        idx_b = rng.choice(cands_b)

        if ponte["smiles"] is None:
            combo = Chem.CombineMols(mol_a, mol_b)
            rw = Chem.RWMol(combo)
            bond_type = ponte.get("bond", Chem.BondType.SINGLE)
            rw.AddBond(idx_a, mol_a.GetNumAtoms() + idx_b, bond_type)
            mol_res = rw.GetMol()
            log = (
                f"Acoplamento direto ({'dupla' if bond_type == Chem.BondType.DOUBLE else 'simples'}) "
                f"entre {mol_a.GetAtomWithIdx(idx_a).GetSymbol()}#{idx_a} de '{nome_a}' e "
                f"{mol_b.GetAtomWithIdx(idx_b).GetSymbol()}#{idx_b} de '{nome_b}'."
            )
        else:
            linker = Chem.MolFromSmiles(ponte["smiles"])
            ab = Chem.CombineMols(mol_a, linker)
            offset_l = mol_a.GetNumAtoms()
            abc = Chem.CombineMols(ab, mol_b)
            offset_b = ab.GetNumAtoms()

            rw = Chem.RWMol(abc)
            rw.AddBond(idx_a, offset_l + ponte["in_idx"], Chem.BondType.SINGLE)
            rw.AddBond(offset_l + ponte["out_idx"], offset_b + idx_b, Chem.BondType.SINGLE)
            mol_res = rw.GetMol()
            log = (
                f"'{nome_a}' ({mol_a.GetAtomWithIdx(idx_a).GetSymbol()}#{idx_a}) acoplado a "
                f"'{nome_b}' ({mol_b.GetAtomWithIdx(idx_b).GetSymbol()}#{idx_b}) via {ponte_nome}."
            )

        try:
            Chem.SanitizeMol(mol_res)
        except Exception:
            mol_res.UpdatePropertyCache(strict=False)

        smi_res = Chem.MolToSmiles(mol_res)
        p1 = re.sub(r"[^A-Za-zÀ-ÿ]", "", nome_a.split()[0])[:5]
        p2 = re.sub(r"[^A-Za-zÀ-ÿ]", "", nome_b.split()[0])[:5].lower()
        nome_fict = f"{p1}-{p2}ol (Fictícia)"
        return mol_res, smi_res, nome_fict, log


# ==============================================================================
# 7. SIMULADOR DE ESTABILIDADE FÍSICO-QUÍMICA E EXPLICADOR
# ==============================================================================
class StabilitySimulator:
    """
    Avalia se uma molécula (real ou fictícia) tende a ser estável, metaestável,
    instável ou quimicamente inviável, retornando justificativas técnicas detalhadas.
    """

    # Padrões SMARTS de subestruturas lábeis, reativas ou energeticamente tensionadas
    SMARTS_ALERTAS = [
        (
            "Cadeia de Trióxido (-O-O-O-)",
            "[OX2][OX2][OX2]",
            42,
            "Três oxigênios ligados em sequência têm ligações O–O muito fracas e decompõem-se explosivamente liberando O₂.",
        ),
        (
            "Ligação Peróxido (-O-O-)",
            "[OX2][OX2]",
            24,
            "A ligação simples O–O possui baixa energia de dissociação (~34 kcal/mol), rompendo-se facilmente em radicais livres com calor ou luz.",
        ),
        (
            "Grupo Azida / Polinitrogênio (N–N–N)",
            "[#7]~[#7]~[#7]",
            26,
            "Sequências de 3 ou mais nitrogênios têm grande impulso termodinâmico para se decompor liberando gás nitrogênio (N₂).",
        ),
        (
            "Ligação Azo / Diazo (-N=N-)",
            "[#7]=[#7]",
            14,
            "Ligações N=N são termicamente e fotoquimicamente sensíveis, podendo liberar N₂ e formar radicais.",
        ),
        (
            "Ligação Hidrazina (N–N)",
            "[NX3][NX3]",
            10,
            "Ligações simples N–N são relativamente fracas e facilmente oxidadas no ar.",
        ),
        (
            "Gem-diol (Regra de Erlenmeyer)",
            "[CX4]([OX2H])[OX2H]",
            22,
            "Dois grupos –OH no mesmo carbono saturado desidratam espontaneamente para formar uma carbonila (C=O) + água.",
        ),
        (
            "Anel Insaturado de 3 Membros (Ciclopropeno)",
            "[r3]=[r3]",
            32,
            "Dupla ligação em anel de 3 membros impõe tensão angular extrema (~54 kcal/mol), promovendo abertura ou polimerização rápida.",
        ),
        (
            "Anel de 3 Membros Tensionado (Epóxido/Ciclopropano)",
            "[r3]",
            12,
            "Ângulos internos próximos de 60° (muito abaixo dos 109,5° ideais do carbono sp³) geram elevada tensão angular e alta reatividade.",
        ),
        (
            "Anel de 4 Membros Tensionado (ex.: Beta-lactama/Ciclobutano)",
            "[r4]",
            8,
            "Anéis de 4 membros têm tensão angular e torcional significativa (~26 kcal/mol), sendo suscetíveis a abertura de anel.",
        ),
        (
            "Cumuleno / Aleno (C=C=C)",
            "[C]=[C]=[C]",
            18,
            "Duplas ligações acumuladas são altamente reativas e propensas a isomerização ou polimerização.",
        ),
        (
            "Haleto de Acila (-C(=O)Cl/Br/I)",
            "C(=O)[Cl,Br,I]",
            22,
            "Reage vigorosamente com a umidade do ar (hidrólise imediata) formando ácido carboxílico e ácido halogenídrico.",
        ),
        (
            "Anidrido de Ácido",
            "C(=O)OC(=O)",
            12,
            "Grupo sensível à hidrólise na presença de água ou nucleófilos.",
        ),
        (
            "Grupo Nitro (-NO2)",
            "[$([NX3](=O)=O),$([NX3+](=O)[O-])]",
            8,
            "Grupos nitro adicionam oxigênio interno e caráter fortemente retirador de elétrons; em excesso tornam a molécula energeticamente instável.",
        ),
        (
            "Ponte Dissulfeto (-S-S-)",
            "[SX2][SX2]",
            6,
            "Estável em meio oxidante, mas clivada com facilidade na presença de agentes redutores ou tióis.",
        ),
    ]

    @staticmethod
    def _traduzir_erro_sanitizacao(msg: str) -> str:
        if "Explicit valence" in msg:
            return f"Violação da regra de valência/octeto ({msg}). Um átomo recebeu mais ligações do que sua camada eletrônica suporta."
        if "Can't kekulize" in msg:
            return f"Sistema aromático eletronicamente inconsistente ({msg}). A contagem de elétrons π não fecha um anel aromático válido."
        return f"Inconsistência química estrutural detectada pelo RDKit: {msg}"

    @staticmethod
    def _checar_choques_estericos(mol3d: Chem.Mol) -> Tuple[float, int]:
        """
        Mede a menor distância 3D entre átomos pesados separados por >= 3 ligações topológicas.
        Retorna (distancia_minima_A, quantidade_colisoes_severas).
        """
        mol_heavy = Chem.RemoveHs(mol3d)
        n = mol_heavy.GetNumAtoms()
        if n < 4:
            return 9.9, 0

        conf = mol_heavy.GetConformer()
        topo = Chem.GetDistanceMatrix(mol_heavy)
        coords = np.array([list(conf.GetAtomPosition(i)) for i in range(n)], dtype=float)

        min_dist = 9.9
        severos = 0
        for i in range(n):
            for j in range(i + 1, n):
                if topo[i][j] >= 3:
                    d = float(np.linalg.norm(coords[i] - coords[j]))
                    if d < min_dist:
                        min_dist = d
                    if d < 1.85:
                        severos += 1
        return round(min_dist, 2), severos

    @classmethod
    def simulate(cls, smiles: str) -> dict:
        report = {
            "status": "Quimicamente Inviável",
            "cor": "error",
            "score": 0,
            "valida_quimicamente": False,
            "formula": "Indefinida",
            "metricas": {},
            "fatores_positivos": [],
            "alertas_instabilidade": [],
            "resumo_explicativo": "",
            "molblock_3d": None,
        }

        if not smiles or not smiles.strip():
            report["alertas_instabilidade"].append("SMILES vazio.")
            report["resumo_explicativo"] = "Nenhuma estrutura fornecida para simulação."
            return report

        # --- CAMADA 1: PARSING E VALIDAÇÃO DE VALÊNCIA (SANITIZAÇÃO) ---
        mol_raw = Chem.MolFromSmiles(smiles, sanitize=False)
        if mol_raw is None:
            report["alertas_instabilidade"].append("Sintaxe SMILES inválida: não foi possível montar o grafo molecular.")
            report["resumo_explicativo"] = "A estrutura não representa uma conectividade química válida."
            return report

        try:
            mol = Chem.Mol(mol_raw)
            Chem.SanitizeMol(mol)
        except Exception as e:
            report["alertas_instabilidade"].append(cls._traduzir_erro_sanitizacao(str(e)))
            report["resumo_explicativo"] = (
                "A molécula é **quimicamente inviável**: viola regras fundamentais de valência ou aromaticidade, "
                "não podendo existir como espécie neutra estável."
            )
            return report

        # Verifica se há átomos curinga (*)
        if any(a.GetAtomicNum() == 0 for a in mol.GetAtoms()):
            report["alertas_instabilidade"].append(
                "Contém átomos genéricos/curinga (`*`), impedindo simulação energética 3D realista."
            )
            report["score"] = 10
            report["resumo_explicativo"] = "Estrutura aberta com substituintes indefinidos (`*`). Substitua por elementos reais para simular."
            return report

        report["valida_quimicamente"] = True
        report["formula"] = rdMolDescriptors.CalcMolFormula(mol)
        score = 100
        positivos: List[str] = []
        alertas: List[str] = []

        # Checa múltiplos fragmentos desconectados (mistura, não molécula única)
        frags = Chem.GetMolFrags(mol)
        if len(frags) > 1:
            score -= 15
            alertas.append(f"A estrutura contém {len(frags)} fragmentos desconectados (não forma uma única molécula covalente).")

        # Checa radicais livres e cargas formais
        radicais = Descriptors.NumRadicalElectrons(mol)
        if radicais > 0:
            pen = min(40, radicais * 25)
            score -= pen
            alertas.append(
                f"Possui {radicais} elétron(s) desemparelhado(s) (radical livre): espécie extremamente reativa que busca reagir imediatamente."
            )
        else:
            positivos.append("Todas as valências eletrônicas estão completas (sem radicais livres).")

        carga_liquida = Chem.GetFormalCharge(mol)
        atomos_carregados = sum(1 for a in mol.GetAtoms() if a.GetFormalCharge() != 0)
        if carga_liquida != 0:
            score -= min(25, abs(carga_liquida) * 12)
            alertas.append(
                f"Carga líquida formal de {carga_liquida:+d}: só estabiliza em solução ou como sal acompanhado de contra-íon."
            )
        elif atomos_carregados >= 4:
            score -= 10
            alertas.append(f"Separação interna elevada de cargas ({atomos_carregados} átomos formalmente carregados).")

        # --- CAMADA 2: DETECÇÃO DE GRUPOS INSTÁVEIS / REATIVOS (SMARTS) ---
        nitro_count = 0
        for nome_alerta, smarts, penalidade, explicacao in cls.SMARTS_ALERTAS:
            patt = Chem.MolFromSmarts(smarts)
            if patt is None:
                continue
            matches = mol.GetSubstructMatches(patt)
            if not matches:
                continue
            qtd = len(matches)
            if "Grupo Nitro" in nome_alerta:
                nitro_count = qtd
                if qtd >= 2:
                    pen_total = min(40, qtd * 12)
                    score -= pen_total
                    alertas.append(
                        f"{qtd} grupos Nitro detectados: alta densidade energética e risco de decomposição exotérmica ({explicacao})"
                    )
                else:
                    score -= 4
                    alertas.append(f"1 grupo Nitro detectado: {explicacao}")
            else:
                pen_total = min(45, penalidade + (qtd - 1) * int(penalidade * 0.5))
                score -= pen_total
                alertas.append(f"{nome_alerta} ({qtd}x): {explicacao}")

        if not alertas:
            positivos.append("Nenhum grupo funcional explosivo, peróxido, radicalar ou altamente lábil foi detectado.")

        # --- CAMADA 3: SIMULAÇÃO 3D & ENERGIA DE TENSÃO (UFF / MMFF94) ---
        heavy_atoms = max(1, mol.GetNumHeavyAtoms())
        uff_energy = None
        uff_per_atom = None
        min_dist_3d = None
        colisoes = 0
        ff_usado = "UFF"

        try:
            mol3d = Chem.AddHs(mol)
            params = AllChem.ETKDGv3()
            params.randomSeed = 42
            params.useRandomCoords = True
            embed_ok = AllChem.EmbedMolecule(mol3d, params)
            if embed_ok != 0:
                embed_ok = AllChem.EmbedMolecule(mol3d, useRandomCoords=True, randomSeed=7)

            if embed_ok == 0:
                # Otimização geométrica 3D (MMFF94 se suportado, senão UFF)
                if AllChem.MMFFHasAllMoleculeParams(mol3d):
                    AllChem.MMFFOptimizeMolecule(mol3d, maxIters=500)
                    ff_usado = "MMFF94 + UFF"
                else:
                    AllChem.UFFOptimizeMolecule(mol3d, maxIters=500)
                    ff_usado = "UFF"

                # Energia de tensão de referência no UFF (zero = geometria sem tensão)
                uff_ff = AllChem.UFFGetMoleculeForceField(mol3d)
                if uff_ff is not None:
                    uff_ff.Minimize(maxIts=300)
                    uff_energy = round(float(uff_ff.CalcEnergy()), 2)
                    uff_per_atom = round(uff_energy / heavy_atoms, 2)

                min_dist_3d, colisoes = cls._checar_choques_estericos(mol3d)
                report["molblock_3d"] = Chem.MolToMolBlock(mol3d)

                # Avalia tensão conformacional UFF
                if uff_per_atom is not None:
                    if uff_per_atom <= 4.5:
                        positivos.append(
                            f"Baixa energia de tensão 3D ({uff_per_atom} kcal/mol por átomo pesado), indicando ângulos e comprimentos de ligação bem acomodados."
                        )
                    elif uff_per_atom <= 9.5:
                        score -= 12
                        alertas.append(
                            f"Tensão conformacional moderada ({uff_per_atom} kcal/mol por átomo pesado): a molécula sofre algum estresse geométrico/torcional."
                        )
                    elif uff_per_atom <= 16.0:
                        score -= 26
                        alertas.append(
                            f"Alta energia de tensão 3D ({uff_per_atom} kcal/mol por átomo pesado): forte distorção de ângulos ou repulsão interna."
                        )
                    else:
                        score -= 40
                        alertas.append(
                            f"Tensão geométrica extrema ({uff_per_atom} kcal/mol por átomo pesado): estrutura energeticamente muito desfavorável."
                        )

                # Avalia impedimento / colisão estérica 3D
                if colisoes > 0:
                    score -= min(35, colisoes * 15)
                    alertas.append(
                        f"Colisão estérica severa detectada em 3D ({colisoes} par(es) de átomos pesados a {min_dist_3d} Å — sobreposição de nuvens eletrônicas)."
                    )
                elif min_dist_3d is not None and min_dist_3d < 2.25:
                    score -= 10
                    alertas.append(
                        f"Aglomeração estérica moderada (distância mínima não-ligada de {min_dist_3d} Å), aumentando a barreira conformacional."
                    )
                else:
                    positivos.append("Sem colisões estéricas severas na conformação 3D otimizada.")
            else:
                score -= 30
                alertas.append(
                    "Falha ao gerar geometria 3D viável (ETKDGv3): a conectividade impõe restrições espaciais extremas ou anéis impossíveis de fechar sem tensão excessiva."
                )
        except Exception as e:
            score -= 15
            alertas.append(f"Simulação 3D parcial/interrompida: {e}")

        # --- CAMADA 4: DESCRITORES ESTRUTURAIS & ESTABILIDADE DE RESSONÂNCIA ---
        mw = round(Descriptors.MolWt(mol), 2)
        logp = round(Descriptors.MolLogP(mol), 2)
        tpsa = round(Descriptors.TPSA(mol), 2)
        hbd = int(Descriptors.NumHDonors(mol))
        hba = int(Descriptors.NumHAcceptors(mol))
        rot_bonds = int(Descriptors.NumRotatableBonds(mol))
        arom_rings = int(rdMolDescriptors.CalcNumAromaticRings(mol))
        total_rings = int(rdMolDescriptors.CalcNumRings(mol))
        fsp3 = round(rdMolDescriptors.CalcFractionCSP3(mol), 2)
        try:
            qed_val = round(float(QED.qed(mol)), 2)
        except Exception:
            qed_val = 0.0

        if arom_rings >= 1:
            positivos.append(
                f"Estabilização por ressonância aromática ({arom_rings} anel(is) aromático(s)), que distribui elétrons π e reduz a energia interna."
            )
        if mw > 900:
            score -= 8
            alertas.append(f"Massa molar muito elevada ({mw} g/mol): baixa solubilidade e difícil síntese/purificação.")
        if rot_bonds > 15:
            score -= 5
            alertas.append(f"Alta flexibilidade conformacional ({rot_bonds} ligações rotáveis), gerando alto custo entrópico.")

        # --- VEREDITO FINAL ---
        score = max(0, min(100, int(round(score))))
        if score >= 75:
            status, cor = "Estável", "success"
            resumo = (
                "A molécula apresenta **boa estabilidade teórica**: valências completas, geometria 3D sem choques "
                "estéricos relevantes e ausência de grupos altamente lábeis. Tende a existir em condições ambientais normais."
            )
        elif score >= 45:
            status, cor = "Metaestável / Reativa", "warning"
            resumo = (
                "A molécula é **quimicamente possível, porém metaestável ou reativa**: consegue formar uma geometria 3D, "
                "mas carrega tensão estrutural, grupos suscetíveis à hidrólise/oxidação ou cargas que favorecem reações rápidas."
            )
        elif score >= 15:
            status, cor = "Instável", "error"
            resumo = (
                "A molécula é **termodinamicamente/estericamente instável**: combina energia de tensão elevada, "
                "grupos lábeis (como peróxidos/anéis ultra-tensionados) ou choques atômicos 3D. Tende a se decompor ou rearranjar rapidamente."
            )
        else:
            status, cor = "Quimicamente Inviável", "error"
            resumo = (
                "A molécula é **inviável na prática**: acumula falhas estruturais graves ou energia excessiva para se manter íntegra."
            )

        report.update({
            "status": status,
            "cor": cor,
            "score": score,
            "fatores_positivos": positivos,
            "alertas_instabilidade": alertas,
            "resumo_explicativo": resumo,
            "metricas": {
                "massa_molar": mw,
                "logp": logp,
                "tpsa": tpsa,
                "hbd": hbd,
                "hba": hba,
                "rotaveis": rot_bonds,
                "aneis": total_rings,
                "aneis_aromaticos": arom_rings,
                "fsp3": fsp3,
                "qed": qed_val,
                "uff_energia": uff_energy,
                "uff_por_atomo": uff_per_atom,
                "min_dist_3d": min_dist_3d,
                "colisoes_3d": colisoes,
                "campo_forca": ff_usado,
                "atomos_pesados": heavy_atoms,
            },
        })
        return report


# ==============================================================================
# 8. VISUALIZADOR 3D (3Dmol.js)
# ==============================================================================
def render_3d_viewer(molblock_3d: Optional[str], smiles: str = "", height: int = 480):
    if not molblock_3d and smiles:
        sim = StabilitySimulator.simulate(smiles)
        molblock_3d = sim.get("molblock_3d")

    if not molblock_3d:
        st.warning("Visualização 3D indisponível: não foi possível gerar uma conformação 3D válida para esta estrutura.")
        return

    safe_block = molblock_3d.replace("`", "\\`")
    html_3d = f"""
    <script src="https://3Dmol.org/build/3Dmol-min.js"></script>
    <div id="viewer3d" style="width:100%;height:{height}px;position:relative;border-radius:10px;overflow:hidden;border:1px solid #ddd;"></div>
    <script>
      let v = $3Dmol.createViewer("viewer3d", {{backgroundColor:"#0e1117"}});
      v.addModel(`{safe_block}`, "mol");
      v.setStyle({{}}, {{stick:{{radius:0.18, colorscheme:"Jmol"}}, sphere:{{scale:0.28, colorscheme:"Jmol"}}}});
      v.zoomTo();
      v.render();
      v.spin("y", 0.9);
    </script>
    """
    components.html(html_3d, height=height + 15)
    st.caption("Modelo 3D otimizado (MMFF94/UFF). Arraste para girar e use o scroll para dar zoom.")

def mostrar_painel_simulacao(
    smiles: str,
    nome: str,
    gemini_svc: GeminiService,
    origem_info: str = "",
    key_prefix: str = "sim",
):

# def mostrar_painel_simulacao(smiles: str, nome: str, gemini_svc: GeminiService, origem_info: str = ""):
    sim = StabilitySimulator.simulate(smiles)
    st.session_state["last_simulation"] = sim

    # Cabeçalho de Veredito
    c_ver1, c_ver2, c_ver3 = st.columns([1.4, 1, 1])
    with c_ver1:
        if sim["cor"] == "success":
            st.success(f"### ✅ Veredito: {sim['status']}")
        elif sim["cor"] == "warning":
            st.warning(f"### ⚠️ Veredito: {sim['status']}")
        else:
            st.error(f"### ❌ Veredito: {sim['status']}")
    with c_ver2:
        st.metric("Índice de Estabilidade", f"{sim['score']} / 100")
        st.progress(sim["score"] / 100.0)
    with c_ver3:
        m = sim.get("metricas", {})
        uff_txt = f"{m['uff_por_atomo']} kcal/mol" if m.get("uff_por_atomo") is not None else "N/A"
        st.metric("Tensão 3D / Átomo (UFF)", uff_txt)
        st.caption(f"Fórmula: **{sim['formula']}** | Valência: **{'OK' if sim['valida_quimicamente'] else 'Violada'}**")

    st.markdown(sim["resumo_explicativo"])

    # Explicação detalhada do porquê
    col_p, col_a = st.columns(2)
    with col_p:
        st.markdown("#### 🟢 Por que tende a estabilizar")
        if sim["fatores_positivos"]:
            for item in sim["fatores_positivos"]:
                st.markdown(f"- {item}")
        else:
            st.caption("Nenhum fator estabilizante relevante identificado.")

    with col_a:
        st.markdown("#### 🔴 Por que gera instabilidade / alertas")
        if sim["alertas_instabilidade"]:
            for item in sim["alertas_instabilidade"]:
                st.markdown(f"- {item}")
        else:
            st.caption("Nenhum alerta estrutural ou estérico detectado.")

    # Métricas físico-químicas
    m = sim.get("metricas", {})
    if m:
        st.divider()
        st.markdown("#### 📊 Propriedades Físico-Químicas Simuladas")
        mc1, mc2, mc3, mc4, mc5, mc6 = st.columns(6)
        mc1.metric("Massa Molar", f"{m['massa_molar']} g/mol")
        mc2.metric("LogP", f"{m['logp']}")
        mc3.metric("TPSA", f"{m['tpsa']} Å²")
        mc4.metric("Fração sp³", f"{m['fsp3']}")
        mc5.metric("Anéis (Arom.)", f"{m['aneis']} ({m['aneis_aromaticos']})")
        mc6.metric("QED (Fármaco)", f"{m['qed']}")

        if m.get("uff_energia") is not None:
            st.caption(
                f"Campo de força: **{m['campo_forca']}** | Energia UFF total: **{m['uff_energia']} kcal/mol** | "
                f"Menor distância não-ligada 3D: **{m['min_dist_3d']} Å** | Colisões severas: **{m['colisoes_3d']}**"
            )

    # Parecer aprofundado opcional com Gemini (se .env configurado)
    if gemini_svc.enabled:
        if st.button(
            "🧠 Gerar Explicação Química Aprofundada (Gemini)",
            key=f"deep_ai_{key_prefix}_{smiles[:16]}",
        ):
            with st.spinner("Consultando análise termodinâmica e cinética via Gemini..."):
                parecer = gemini_svc.explain_stability_deeply(smiles, sim, origem_info)
                if parecer:
                    st.info(parecer)
    st.divider()
    st.markdown("#### 🧊 Conformação 3D Otimizada")
    render_3d_viewer(sim.get("molblock_3d"), smiles=smiles)
    return sim


# ==============================================================================
# 9. INTERFACE PRINCIPAL STREAMLIT
# ==============================================================================
def main():
    st.title("🧬 Cognos Molecular AI — Catálogo, Combinador & Simulador de Estabilidade")
    db = DatabaseManager()
    gemini_svc = GeminiService(GEMINI_API_KEY)

    with st.sidebar:
        st.header("⚙️ Status do Motor")
        st.caption(f"📦 Catálogo offline: **{len(CATALOGO_MOLECULAS)} moléculas**")
        if gemini_svc.enabled:
            st.success("IA Gemini ativa via `.env`")
        else:
            st.info("Modo Offline (RDKit + Catálogo). Para nomeação/explicação IA, defina `GEMINI_API_KEY` no `.env`.")

        st.divider()
        st.header("📚 Biblioteca Salva (SQLite)")
        df = db.get_all_molecules()
        if not df.empty:
            cols_show = [c for c in ["name", "formula", "stability_status", "stability_score"] if c in df.columns]
            st.dataframe(df[cols_show], hide_index=True, use_container_width=True)
            csv = df.to_csv(index=False).encode("utf-8")
            st.download_button("📥 Baixar Planilha CSV", csv, "biblioteca_molecular.csv", "text/csv", use_container_width=True)
        else:
            st.info("Nenhuma molécula salva ainda.")

    tab_cat, tab_comb, tab_sim = st.tabs([
        "📚 1. Catálogo & Analisador",
        "⚗️ 2. Combinador de Moléculas Fictícias",
        "🔬 3. Simulador de Estabilidade & 3D",
    ])

    # ==========================================================================
    # ABA 1: CATÁLOGO EXTENSO + RESOLVER ORIGINAL
    # ==========================================================================
    with tab_cat:
        st.subheader("Catálogo de Fórmulas e Moléculas")
        categorias = ["Todas"] + sorted({v["categoria"] for v in CATALOGO_MOLECULAS.values()})
        cf1, cf2 = st.columns([1.2, 2])
        cat_sel = cf1.selectbox("Filtrar por categoria:", categorias)
        busca_txt = cf2.text_input("Buscar por nome, fórmula ou descrição:", placeholder="Ex: C8H10N4O2, Dopamina, anel, vitamina...")

        linhas_cat = []
        nomes_filtrados = []
        for nome, info in CATALOGO_MOLECULAS.items():
            if cat_sel != "Todas" and info["categoria"] != cat_sel:
                continue
            alvo = f"{nome} {info['formula']} {info['categoria']} {info['descricao']}".lower()
            if busca_txt.strip() and busca_txt.strip().lower() not in alvo:
                continue
            nomes_filtrados.append(nome)
            linhas_cat.append({
                "Molécula": nome,
                "Fórmula": info["formula"],
                "Categoria": info["categoria"],
                "SMILES": info["smiles"],
                "Descrição": info["descricao"],
            })

        st.dataframe(pd.DataFrame(linhas_cat), hide_index=True, use_container_width=True, height=250)

        if nomes_filtrados:
            cs1, cs2 = st.columns([3, 1])
            mol_cat_sel = cs1.selectbox("Selecionar do catálogo para inspecionar e simular:", nomes_filtrados)
            if cs2.button("🧬 Carregar Selecionada", type="primary", use_container_width=True):
                info = CATALOGO_MOLECULAS[mol_cat_sel]
                mol_obj = MoleculeFactory.create_mol(info["smiles"], is_smiles=True)
                st.session_state["current_mol"] = mol_obj
                st.session_state["current_smiles"] = info["smiles"]
                st.session_state["suggested_name"] = mol_cat_sel
                st.session_state["current_origin"] = f"Catálogo ({info['categoria']})"
                st.rerun()

        st.divider()
        st.subheader("Pesquisa Livre (Nome, SMILES ou CAS)")
        col1, col2 = st.columns([1, 3])
        input_type = col1.selectbox("Tipo de Entrada", ["Nome / Descrição", "SMILES (Raw)", "CAS Number"])
        ph = "Ex: paracetamol, cafeína, dopamina..." if input_type == "Nome / Descrição" else "Ex: CC(=O)Oc1ccccc1C(=O)O"
        user_input = col2.text_input("Entrada", placeholder=ph)

        if st.button("Analisar & Gerar 🧬", use_container_width=True):
            if user_input.strip():
                resolver = ChemicalResolver(gemini_svc)
                with st.spinner("Processando estrutura..."):
                    mol, final_smiles, suggested_name = resolver.resolve(input_type, user_input)
                    if mol:
                        st.session_state["current_mol"] = mol
                        st.session_state["current_smiles"] = final_smiles
                        st.session_state["suggested_name"] = suggested_name
                        st.session_state["current_origin"] = f"Busca ({input_type})"
                    else:
                        st.error("Não foi possível processar a estrutura.")

        if "current_mol" in st.session_state and st.session_state["current_mol"] is not None:
            st.divider()
            mol = st.session_state["current_mol"]
            final_smiles = st.session_state["current_smiles"]
            try:
                formula_str = rdMolDescriptors.CalcMolFormula(mol)
            except Exception:
                formula_str = "Indefinida (Estrutura Aberta)"

            c1, c2 = st.columns([1, 1])
            with c1:
                img = Draw.MolToImage(mol, size=(500, 500))
                st.image(img, caption="Renderização 2D", use_container_width=True)
            with c2:
                st.subheader("📝 Dados & Salvamento")
                final_name = st.text_input("Nome da Molécula:", value=st.session_state.get("suggested_name", "Nova Molécula"))
                st.text_area("SMILES", final_smiles, height=70)
                st.info(f"Fórmula Química: **{formula_str}** | Origem: **{st.session_state.get('current_origin', 'Manual')}**")

                sim_rapida = StabilitySimulator.simulate(final_smiles)
                st.caption(f"Estabilidade estimada: **{sim_rapida['status']} ({sim_rapida['score']}/100)** — veja detalhes completos na Aba 3.")

                col_save, col_dl = st.columns(2)
                with col_save:
                    if st.button("💾 Salvar no Banco", use_container_width=True):
                        if db.save_molecule(
                            final_name,
                            final_smiles,
                            formula_str,
                            sim_rapida["status"],
                            sim_rapida["score"],
                            st.session_state.get("current_origin", "Manual"),
                        ):
                            st.toast(f"Salvo: {final_name}", icon="✅")
                            st.rerun()
                with col_dl:
                    buf = io.BytesIO()
                    img.save(buf, format="PNG")
                    st.download_button("📥 Download PNG", buf.getvalue(), f"{final_name}.png", "image/png", use_container_width=True)

    # ==========================================================================
    # ABA 2: COMBINADOR DE MOLÉCULAS FICTÍCIAS
    # ==========================================================================
    with tab_comb:
        st.subheader("⚗️ Laboratório de Combinação (Gerador de Moléculas Fictícias)")
        st.caption("Escolha duas moléculas do catálogo (ou digite SMILES próprios) e combine-as para testar sua estabilidade química e 3D.")

        nomes_cat = sorted(CATALOGO_MOLECULAS.keys())
        opcoes_fonte = nomes_cat + ["✏️ Digitar SMILES personalizado"]

        ca, cb = st.columns(2)
        with ca:
            sel_a = st.selectbox("Molécula A:", opcoes_fonte, index=nomes_cat.index("Cafeína") if "Cafeína" in nomes_cat else 0)
            if sel_a == "✏️ Digitar SMILES personalizado":
                smi_a = st.text_input("SMILES da Molécula A:", value="c1ccccc1", key="smi_a_custom")
                nome_a = "CustomA"
            else:
                smi_a = CATALOGO_MOLECULAS[sel_a]["smiles"]
                nome_a = sel_a
                st.caption(f"Fórmula: **{CATALOGO_MOLECULAS[sel_a]['formula']}** — {CATALOGO_MOLECULAS[sel_a]['descricao']}")
            mol_a_prev = Chem.MolFromSmiles(smi_a)
            if mol_a_prev:
                st.image(Draw.MolToImage(mol_a_prev, size=(320, 220)), caption=f"Molécula A: {nome_a}")

        with cb:
            sel_b = st.selectbox("Molécula B:", opcoes_fonte, index=nomes_cat.index("Dopamina") if "Dopamina" in nomes_cat else 1)
            if sel_b == "✏️ Digitar SMILES personalizado":
                smi_b = st.text_input("SMILES da Molécula B:", value="CCO", key="smi_b_custom")
                nome_b = "CustomB"
            else:
                smi_b = CATALOGO_MOLECULAS[sel_b]["smiles"]
                nome_b = sel_b
                st.caption(f"Fórmula: **{CATALOGO_MOLECULAS[sel_b]['formula']}** — {CATALOGO_MOLECULAS[sel_b]['descricao']}")
            mol_b_prev = Chem.MolFromSmiles(smi_b)
            if mol_b_prev:
                st.image(Draw.MolToImage(mol_b_prev, size=(320, 220)), caption=f"Molécula B: {nome_b}")

        st.divider()
        ce1, ce2, ce3 = st.columns([1.4, 1.6, 0.8])
        estrategia = ce1.selectbox(
            "Estratégia de Combinação:",
            [
                "Ponte Funcional (Linker)",
                "Acoplamento Covalente Direto",
                "Hibridização (Corte e Costura)",
                "Experimental / Forçado (Teste de Limite)",
            ],
        )

        if estrategia == "Ponte Funcional (Linker)":
            ponte_sel = ce2.selectbox("Escolha a Ponte Química:", list(PONTES_FUNCIONAIS.keys()), index=5)
            ce2.caption(PONTES_FUNCIONAIS[ponte_sel]["desc"])
        elif estrategia == "Acoplamento Covalente Direto":
            ponte_sel = ce2.selectbox(
                "Tipo de Ligação:",
                ["Ligação Direta Simples (A—B)", "Ligação Direta Dupla (A=B)"],
            )
        else:
            ponte_sel = "Ligação Direta Simples (A—B)"
            ce2.caption("Fusão estrutural automática entre as moléculas selecionadas.")

        seed_val = ce3.number_input("Seed (0 = aleatório)", min_value=0, max_value=99999, value=0, step=1)

        if st.button("⚗️ Gerar Nova Molécula Fictícia e Simular Estabilidade", type="primary", use_container_width=True):
            eff_seed = None if seed_val == 0 else int(seed_val)
            mol_c, smi_c, nome_fict, log_op = MoleculeCombiner.combine(
                smi_a, smi_b, nome_a, nome_b, estrategia, ponte_sel, seed=eff_seed
            )
            if mol_c is not None and smi_c:
                if gemini_svc.enabled:
                    nome_ia = gemini_svc.generate_name_for_structure(smi_c)
                    if nome_ia and "Erro" not in nome_ia:
                        nome_fict = nome_ia
                st.session_state["current_mol"] = mol_c
                st.session_state["current_smiles"] = smi_c
                st.session_state["suggested_name"] = nome_fict
                st.session_state["current_origin"] = f"Combinação ({nome_a} + {nome_b})"
                st.session_state["comb_result"] = {
                    "mol": mol_c,
                    "smiles": smi_c,
                    "nome": nome_fict,
                    "log": log_op,
                    "origem": f"{nome_a} + {nome_b} [{estrategia}]",
                }
            else:
                st.error(log_op or "Falha ao combinar as moléculas selecionadas.")

        if "comb_result" in st.session_state:
            res = st.session_state["comb_result"]
            st.divider()
            st.subheader(f"🧪 Resultado Gerado: {res['nome']}")
            st.caption(res["log"])

            cr1, cr2 = st.columns([1, 1.3])
            with cr1:
                try:
                    img_c = Draw.MolToImage(res["mol"], size=(460, 400))
                    st.image(img_c, caption="Nova Molécula Fictícia (2D)", use_container_width=True)
                except Exception:
                    st.warning("Renderização 2D indisponível para estrutura com valência violada.")
            with cr2:
                nome_edit = st.text_input("Nome da nova molécula:", value=res["nome"], key="comb_name_edit")
                st.code(res["smiles"], language="text")
                sim_c = StabilitySimulator.simulate(res["smiles"])

                if st.button("💾 Salvar Molécula Fictícia no Banco", use_container_width=True):
                    if db.save_molecule(
                        nome_edit, res["smiles"], sim_c["formula"], sim_c["status"], sim_c["score"], res["origem"]
                    ):
                        st.toast(f"Molécula '{nome_edit}' salva no SQLite!", icon="✅")
                        st.rerun()

            st.divider()
            mostrar_painel_simulacao(
                res["smiles"],
                res["nome"],
                gemini_svc,
                origem_info=res["origem"],
                key_prefix="comb",
            )

    # ==========================================================================
    # ABA 3: SIMULADOR DEDICADO DE ESTABILIDADE & 3D
    # ==========================================================================
    with tab_sim:
        st.subheader("🔬 Simulador Físico-Químico de Estabilidade")
        smi_default = st.session_state.get("current_smiles", "CC(=O)Oc1ccccc1C(=O)O")
        nome_default = st.session_state.get("suggested_name", "Molécula Ativa")

        smi_sim_input = st.text_input(
            "SMILES para simular (preenchido automaticamente com a última molécula carregada ou combinada):",
            value=smi_default,
        )
        if smi_sim_input.strip():
            mostrar_painel_simulacao(
                smi_sim_input.strip(),
                nome_default,
                gemini_svc,
                origem_info=st.session_state.get("current_origin", "Simulação Direta"),
                key_prefix="tab_sim",
            )


if __name__ == "__main__":
    main()