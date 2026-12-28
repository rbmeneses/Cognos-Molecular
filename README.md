# 🧬 Cognos Molecular AI

Aplicação em Python/Streamlit que une quimioinformática (RDKit/CIRpy) e IA generativa (Google Gemini) para analisar, gerar, visualizar e catalogar estruturas moleculares.

![Interface do Cognos Molecular AI](Captura%20de%20tela%202026-12-28%20201007.png)

## ✨ Funcionalidades

- **🔬 Catálogo & Analisador** — busca por nome, SMILES ou CAS, descritores físico-químicos (massa, LogP, TPSA, doadores/aceitadores de H), regras de Lipinski/Veber, alertas estruturais, estrutura 2D, biblioteca local de compostos e interpretação com Google Gemini.
- **⚗️ Combinador de Moléculas** — fusão de duas estruturas para gerar moléculas teóricas, com avaliação heurística de estabilidade.
- **📊 Simulador de Estabilidade & 3D** — estimativas exploratórias de estabilidade físico-química e visualização tridimensional.
- **🧊 Simulação 3D** — nova aba descrita abaixo.

## 🧊 Nova aba: Simulação 3D

A aba **Simulação 3D** exibe a molécula selecionada em três dimensões, **girando automaticamente** (rotação animada), com controles para arrastar, aproximar/afastar e inspecionar a geometria da estrutura.

- **Conformação gerada com RDKit:** os hidrogênios são adicionados, uma conformação 3D é embutida (ETKDG) e a geometria é otimizada com o campo de força **MMFF**; quando o MMFF não está parametrizado para a molécula, o app recorre ao **UFF** como alternativa.
- **Renderização no navegador:** o visualizador 3D usa **py3Dmol / 3Dmol.js carregado via CDN**, incorporado à página do Streamlit — é preciso conexão com a internet para o script da CDN carregar, e nenhuma dependência Python adicional é necessária para essa visualização.
- **Estilos de representação:** modelos como *stick* (varetas) e *sphere* (esferas) ajudam a enxergar ligações, ângulos e volume molecular.

![Molécula em 3D na Simulação 3D](Captura%20de%20tela%202026-12-28%20201738.png)

> ⚠️ **Aviso importante:** a Simulação 3D é apenas uma **visualização geométrica** de uma conformação calculada por campo de força. Ela **não é um teste de eficácia, de segurança nem de toxicidade**, não substitui ensaios laboratoriais, estudos pré-clínicos/clínicos ou avaliação profissional, e nenhuma conclusão terapêutica deve ser tirada dela. O mesmo vale para os escores heurísticos de estabilidade exibidos no app: são estimativas exploratórias, não validações científicas.

## 📸 Capturas de tela

| Catálogo & Analisador | Estabilidade e interpretação |
| --- | --- |
| ![Análise molecular com descritores](Captura%20de%20tela%202026-12-28%20201007.png) | ![Estabilidade físico-química](Captura%20de%20tela%202026-12-28%20201045.png) |

| Combinador de Moléculas | Biblioteca de Compostos |
| --- | --- |
| ![Combinador de moléculas](Captura%20de%20tela%202026-12-28%20200923.png) | ![Biblioteca de compostos](Captura%20de%20tela%202026-12-28%20202138.png) |

## 🚀 Como executar

Pré-requisitos: Python 3.10+ e, para os recursos de IA, uma chave de API do Google Gemini (informada na barra lateral do app).

```bash
git clone https://github.com/rbmeneses/Cognos-Molecular.git
cd Cognos-Molecular
pip install -r requirements.txt
streamlit run molecular.py
```

No Windows, também é possível iniciar pelo arquivo `molecular.bat` incluído no repositório.

## 🗂️ Estrutura do projeto

```text
Cognos-Molecular/
├── molecular.py        # aplicação Streamlit (arquivo principal)
├── molecular.bat       # atalho de execução no Windows
├── requirements.txt    # dependências Python
├── README.md           # este arquivo
└── Captura de tela *.png  # capturas de tela da interface
```

## 🛠️ Tecnologias

Python · Streamlit · RDKit · CIRpy · Google Gemini · py3Dmol/3Dmol.js (via CDN) · SQLite

## 📄 Licença

Distribuído sob a licença MIT. Veja o arquivo de licença do repositório, quando presente.
