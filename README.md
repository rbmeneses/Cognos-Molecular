# 🧬 Cognos Molecular AI — Simulador & Combinador Molecular

![Python Version](https://img.shields.io/badge/Python-3.9%2B-blue?style=for-the-badge&logo=python)
![Streamlit](https://img.shields.io/badge/Streamlit-1.30%2B-FF4B4B?style=for-the-badge&logo=streamlit)
![RDKit](https://img.shields.io/badge/RDKit-2023.09%2B-green?style=for-the-badge)
![Google Gemini AI](https://img.shields.io/badge/Google%20Gemini-2.5%20Flash-8E44AD?style=for-the-badge&logo=google)
![License](https://img.shields.io/badge/License-MIT-yellow?style=for-the-badge)

O **Cognos Molecular AI** é uma plataforma avançada de quimioinformática e modelagem molecular baseada em web, projetada para a exploração, combinação e simulação de estabilidade físico-química de compostos reais e teóricos (fictícios). 

Unindo o poder computacional do **RDKit** com a inteligência contextual do **Google Gemini AI** e renderização 3D interativa em tempo real via **3Dmol.js**, a aplicação permite prever a viabilidade termodinâmica, tensão estrutural e alertas de reatividade de novas moléculas com alta precisão.

---

## 📑 Sumário

- [Recursos Principais](#-recursos-principais)
- [Arquitetura & Metodologia de Simulação](#-arquitetura--metodologia-de-simulação)
- [Tecnologias Utilizadas](#-tecnologias-utilizadas)
- [Pré-requisitos e Instalação](#-pré-requisitos-e-instalação)
- [Configuração de Variáveis de Ambiente](#-configuração-de-variáveis-de-ambiente)
- [Estrutura do Projeto](#-estrutura-do-projeto)
- [Guia de Uso da Aplicação](#-guia-de-uso-da-aplicação)
- [Esquema do Banco de Dados (SQLite)](#-esquema-do-banco-de-dados-sqlite)
- [Solução de Problemas (Troubleshooting)](#-solução-de-problemas-troubleshooting)
- [Licença](#-licença)

---

## ✨ Recursos Principais

### 📚 1. Catálogo Extenso & Pesquisador Multimodo
- **Base Local Integrada:** 72 compostos pré-catalogados categorizados em *Fármacos*, *Neurotransmissores*, *Aminoácidos*, *Vitaminas*, *Bioativos*, *Orgânicos*, *Solventes* e *Reativos/Energéticos*.
- **Resolução Multiatributo:** Busca por Nome Comercial/IUPAC, notação SMILES raw ou número CAS via integração híbrida local, **CIRpy (NCI/NIH)** e **Google Gemini AI**.
- **Exportação de Dados:** Download da biblioteca em formato `.csv` e estruturas renderizadas 2D em `.png`.

### ⚗️ 2. Laboratório de Combinação Molecular (Moléculas Fictícias)
Permite fundir duas moléculas distintas para criar novos andaimes (*scaffolds*) teóricos através de 4 estratégias:
1. **Ponte Funcional (Linker):** Conexão via 12 tipos de pontes químicas (Éter, Amida, Éster, Dissulfeto, Peróxido, Trióxido, Ciclopropano, etc.).
2. **Acoplamento Covalente Direto:** Conexão direta via ligação simples (A—B) ou dupla (A=B).
3. **Hibridização (Corte e Costura):** Quebra topológica de ligações não-cíclicas para isolar e fundir os maiores fragmentos funcionais de cada molécula.
4. **Experimental / Forçado (Teste de Limite):** Indução deliberada de violações de valência, geometria tensionada ou hipervalência para estressar o motor de estabilidade.

### 🔬 3. Simulador de Estabilidade Físico-Química Multi-camada
Avaliação da integridade química e cálculo do **Índice de Estabilidade (0 a 100)** categorizado em:
- 🟢 **Estável** ($\ge 75$)
- 🟡 **Metaestável / Reativa** ($45 - 74$)
- 🔴 **Instável** ($15 - 44$)
- ❌ **Quimicamente Inviável** ($< 15$)

### 🧊 4. Visualização 3D Interativa
- Geração de conformações 3D otimizadas energeticamente usando campos de força **MMFF94** ou **UFF**.
- Renderização gráfica baseada em WebGL via **3Dmol.js** com rotação automática, zoom e esquema de cores por elemento (*Jmol convention*).

---

## 📐 Arquitetura & Metodologia de Simulação

O motor de simulação de estabilidade (`StabilitySimulator`) executa uma análise em **4 Camadas Computacionais**:

```
 ┌─────────────────────────────────────────────────────────┐
 │ Camada 1: Parsing, Sanitização e Valência Eletrônica    │
 └────────────────────────────┬────────────────────────────┘
                              │
 ┌────────────────────────────▼────────────────────────────┐
 │ Camada 2: Detecção de Subestruturas Lábeis (SMARTS)      │
 └────────────────────────────┬────────────────────────────┘
                              │
 ┌────────────────────────────▼────────────────────────────┐
 │ Camada 3: Simulação 3D, Campos de Força & Choques       │
 └────────────────────────────┬────────────────────────────┘
                              │
 ┌────────────────────────────▼────────────────────────────┐
 │ Camada 4: Descritores Físico-Químicos & QED              │
 └─────────────────────────────────────────────────────────┘
```

1. **Camada 1 (Sanitização e Valência):** Verifica regras de octeto, aromaticidade (Kekulização) e presença de radicais livres. Violações graves classificam a molécula como *Quimicamente Inviável*.
2. **Camada 2 (Padrões SMARTS de Instabilidade):** Mapeamento de grupos de alto risco energético ou hidrolítico (Ex: Peróxidos, Trióxidos, Azidas, Cumulenos, Haletos de Acila, Gem-dióis, Anéis insaturados de 3 membros).
3. **Camada 3 (Minimização Geométrica 3D):** Otimização conformacional via ETKDGv3 + Minimização UFF/MMFF94. Avalia **Energia de Tensão por Átomo Pesado** ($kcal/mol$) e detecta colisões estéricas atômicas ($d < 1.85\text{ Å}$).
4. **Camada 4 (Análise Quantitativa):** Avaliação de estabilização por ressonância aromática, massa molar ($MW$), coeficiente de partição ($LogP$), área de superfície polar ($TPSA$), fração $sp^3$ ($Fsp3$) e pontuação de druglikeness ($QED$).

---

## 🛠️ Tecnologias Utilizadas

* **Linguagem:** Python 3.9+
* **Interface Gráfica:** [Streamlit](https://streamlit.io/)
* **Motor Quimioinformático:** [RDKit](https://www.rdkit.org/)
* **Inteligência Artificial:** [Google GenAI SDK](https://pypi.org/project/google-genai/) (Suporte aos modelos Gemini 2.5 Flash)
* **Resolução Química Externa:** [CIRpy](https://cirpy.readthedocs.io/) (Chemical Identifier Resolver)
* **Visualização 3D:** [3Dmol.js](http://3dmol.csb.pitt.edu/) (via HTML/JS Component API)
* **Manipulação de Dados:** Pandas, NumPy
* **Banco de Dados:** SQLite3 (Modo WAL ativado)

---

## ⚙️ Pré-requisitos e Instalação

### Pré-requisitos
- **Python 3.9** ou superior instalado.
- Gerenciador de pacotes `pip` atualizado.

### Passo a Passo

1. **Clonar o Repositório:**
   ```bash
   git clone https://github.com/seu-usuario/cognos-molecular-ai.git
   cd cognos-molecular-ai
   ```

2. **Criar e Ativar um Ambiente Virtual:**
   ```bash
   # Linux/macOS
   python3 -m venv venv
   source venv/bin/activate

   # Windows
   python -m venv venv
   venv\Scripts\activate
   ```

3. **Instalar as Dependências:**
   Crie um arquivo `requirements.txt` (se necessário) ou instale diretamente:
   ```bash
   pip install streamlit rdkit pandas numpy python-dotenv cirpy google-genai
   ```

---

## 🔑 Configuração de Variáveis de Ambiente

O projeto utiliza um arquivo `.env` para gerenciar a chave de API da Google Gemini AI.

1. Na raiz do projeto, crie um arquivo chamado `.env`:
   ```bash
   touch .env
   ```

2. Adicione a sua chave de API do Google Gemini:
   ```env
   GEMINI_API_KEY=AIzaSyYourActualApiKeyHere...
   ```

> ℹ️ **Nota:** Se a chave `GEMINI_API_KEY` não for fornecida ou o pacote `google-genai` não estiver instalado, a aplicação entrará automaticamente no **Modo Offline**. Todas as funcionalidades do RDKit, simulações 3D e o catálogo local continuarão funcionando perfeitamente, exceto a geração de nomes via IA e explicações termodinâmicas aprofundadas.

---

## 📁 Estrutura do Projeto

```text
cognos-molecular-ai/
│
├── app.py                  # Código fonte principal do aplicativo Streamlit
├── .env                    # Variáveis de ambiente (API Keys - Não versionar)
├── moleculas.db            # Banco de dados SQLite (Gerado automaticamente em WAL mode)
└── README.md               # Documentação técnica do projeto
```

---

## 🖥️ Guia de Uso da Aplicação

Para iniciar a aplicação, execute o seguinte comando no terminal:

```bash
streamlit run app.py
```

A interface abrirá automaticamente no seu navegador padrão (geralmente em `http://localhost:8501`).

### Navegação pelas Abas

#### Aba 1: 📚 Catálogo & Analisador
- **Explorar Catálogo:** Filtre 72 moléculas por categorias ou busque por palavras-chave na barra de pesquisa. Clique em **"🧬 Carregar Selecionada"** para carregar a estrutura no visualizador.
- **Pesquisa Livre:** Insira nomes comerciais, strings SMILES puras ou números CAS.
- **Painel de Salvamento:** Exiba a estrutura 2D renderizada, altere o nome e salve o registro diretamente no SQLite local.

#### Aba 2: ⚗️ Combinador de Moléculas Fictícias
- Selecione duas moléculas distintas da base de dados ou informe estruturas personalizadas via SMILES.
- Escolha a **Estratégia de Combinação** (Ponte funcional, acoplamento direto, hibridização ou teste forçado).
- Clique em **"⚗️ Gerar Nova Molécula Fictícia e Simular Estabilidade"**. A aplicação gerará uma nova entidade química, preverá um nome científico plausível via IA Gemini e exibirá a análise de estabilidade.

#### Aba 3: 🔬 Simulador de Estabilidade & 3D
- Insira qualquer código SMILES para obter o **Veredito de Estabilidade**.
- Analise a pontuação (0-100), fatores de estabilização, alertas de reatividade e propriedades físico-químicas.
- Interaja com o modelo 3D em tempo real: clique e arraste para rotacionar a molécula, utilize a roda do mouse para zoom.
- *(Opcional)* Clique em **"🧠 Gerar Explicação Química Aprofundada (Gemini)"** para obter um parecer detalhado sobre cinética e síntese gerado por IA.

---

## 🗄️ Esquema do Banco de Dados (SQLite)

O banco de dados `moleculas.db` é inicializado automaticamente com o modo **Write-Ahead Logging (WAL)** para garantir concorrência e integridade dos dados.

### Tabela: `library`

| Coluna | Tipo | Descrição |
| :--- | :--- | :--- |
| `id` | `INTEGER PRIMARY KEY` | Identificador único auto-incremental. |
| `name` | `TEXT` | Nome atribuído à molécula (comum ou IUPAC). |
| `smiles` | `TEXT` | Notação SMILES simplificada da estrutura. |
| `formula` | `TEXT` | Fórmula molecular calculada (Ex: `C9H8O4`). |
| `stability_status` | `TEXT` | Estável, Metaestável / Reativa, Instável ou Inviável. |
| `stability_score` | `INTEGER` | Pontuação de 0 a 100 baseada na simulação físico-química. |
| `origin` | `TEXT` | Origem do dado (`Catálogo`, `Busca`, `Combinação` ou `Manual`). |
| `created_at` | `TEXT` | Data e hora de criação do registro (`YYYY-MM-DD HH:MM:SS`). |

---

## 🛠️ Solução de Problemas (Troubleshooting)

| Sintoma | Causa Provável | Solução |
| :--- | :--- | :--- |
| **Erro ao importar `rdkit`** | Biblioteca RDKit não instalada corretamente no ambiente virtual. | Reinstale via `pip install rdkit`. Em sistemas Linux legados, pode ser necessário instalar `libxrender1`. |
| **Visualizador 3D não carrega** | Bloqueio de scripts CDN no navegador ou SMILES inválido. | Garanta acesso à URL `https://3Dmol.org/build/3Dmol-min.js`. Verifique se a molécula não falhou na sanitização. |
| **"Modo Offline" permanente** | `GEMINI_API_KEY` ausente ou incorreta no arquivo `.env`. | Verifique se o arquivo `.env` está na raiz do projeto e se a chave de API possui permissões para o modelo `gemini-2.5-flash`. |
| **Erro ao resolver CAS Number** | Falha de conexão com os servidores do NIH (CIRpy). | Verifique a sua conexão com a internet. Como alternativa, utilize a busca por SMILES direto ou Nome. |

---

## 📄 Licença

Este projeto está licenciado sob a Licença **MIT** — consulte o arquivo `LICENSE` para obter mais detalhes.

---

<p align="center">
  Desenvolvido com 🧬 pela equipe <b>Cognos Molecular AI</b>
</p>
