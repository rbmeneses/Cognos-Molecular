# 🧪 Cognos Molecular AI

[![Python 3.9+](https://img.shields.io/badge/python-3.9+-blue.svg)](https://www.python.org/downloads/)
![Streamlit](https://img.shields.io/badge/Streamlit-FF4B4B?style=for-the-badge&logo=streamlit)
![Gemini AI](https://img.shields.io/badge/Google%20Gemini-8E75B2?style=for-the-badge&logo=google)
[![RDKit](https://img.shields.io/badge/RDKit-cheminformatics-green.svg)](https://www.rdkit.org/)

[Funcionalidades](#-funcionalidades) • [Instalação](#-instalação) • [Como Usar](#-como-usar) • [Capturas](#-capturas)


**Cognos Molecular AI** é uma aplicação web avançada desenvolvida para visualização, interpretação e recuperação de estruturas químicas 2D. O sistema combina quimiinformática tradicional com Inteligência Artificial Generativa e um motor de parsing com tolerância a falhas (fallback agressivo) capaz de processar desde nomes comerciais até equações SMILES sintaticamente corrompidas ou estruturas hipotéticas.

---

## 📸 Funcionalidades Principais

* **Entrada Multimodal:** Suporte para busca por **Nome/Descrição** (IUPAC, nomes comerciais, PT-BR/EN), **SMILES Direto** ou **Número CAS**.
* **Resolução Química Híbrida:** Integração nativa com o **CIRpy** (Chemical Identifier Resolver) e fallback automático para a **API Google Gemini 2.5 Flash** para interpretação em linguagem natural.
* **Motor de Parsing Tolerante a Falhas (*MoleculeFactory*):** Pipeline de 5 níveis de correção automática para reconstruir moléculas sintaticamente inválidas, com anéis quebrados ou valências impossíveis.
* **Renderização 2D e Exportação:** Visualização clara de vetores moleculares com suporte para download da imagem em alta resolução (PNG).
* **Cálculo de Propriedades:** Estimativa automática de Peso Molecular Exato (MW) para estruturas quimicamente válidas.

---

## 🛠️ Arquitetura do Sistema

O sistema é estruturado em três camadas de serviço principais:

```
                  ┌────────────────────────┐
                  │    Entrada do Usuário  │
                  └───────────┬────────────┘
                              │
               ┌──────────────┴──────────────┐
               ▼                             ▼
       [ CIRpy Resolver ]           [ SMILES Direto ]
               │                             │
        (Falhou / Não SMILES)                │
               ▼                             │
     [ GeminiService (AI) ]                  │
               │                             │
               └──────────────┬──────────────┘
                              ▼
                 ┌────────────────────────┐
                 │    MoleculeFactory     │
                 │   (5 Níveis de Fix)    │
                 └────────────┬───────────┘
                              ▼
                ┌──────────────────────────┐
                │ Renderização 2D (RDKit)  │
                │     & Streamlit UI       │
                └──────────────────────────┘
```

### 1. `GeminiService`
Interface com o modelo `gemini-2.5-flash`. Atua quando os resolutores químicos padrão falham. Atua como um químico especialista que converte nomes triviais ou descrições em notação SMILES válida.

### 2. `MoleculeFactory`
Fábrica de objetos `rdkit.Chem.Mol` com tratamento progressivo de erros. Aplica até 5 estratégias ordenadas por agressividade:
1. **Padrão:** Sanitização rigorosa via RDKit (`MolFromSmiles`).
2. **Leniente:** Leitura desabilitando a verificação estrita de valência (`sanitize=False`).
3. **Substituição por Curingas:** Substituição de símbolos atômicos desconhecidos/inventados (`M`, `R`, `Z`, etc.) pelo átomo coringa `*`.
4. **Desaromatização e Correção:** Conversão de caracteres minúsculos (aromaticidade quebrada) para maiúsculos preservando halogênios e metais de transição comuns (`Cl`, `Br`, `Na`).
5. **Modo Nuclear:** Remoção forçada de índices de anéis abertos (números no SMILES) para forçar o desenho visual de estruturas impossíveis.

### 3. `ChemicalResolver`
Orquestrador de parsing que decide a rota de resolução com base no tipo de entrada selecionado pelo usuário.

---

## 🚀 Instalação e Execução

### Pré-requisitos
* Python 3.9 ou superior
* Pip (gerenciador de pacotes Python)

### 1. Clonar o repositório
```bash
git clone https://github.com/rbmeneses/Cognos-Molecular.git
cd Cognos-Molecular
```

### 2. Criar e ativar um ambiente virtual (Recomendado)
```bash
# Linux/macOS
python3 -m venv venv
source venv/bin/activate

# Windows
python -m venv venv
venv\Scripts\activate
```

### 3. Instalar as dependências
```bash
pip install -r requirements.txt
```

### 4. Executar a aplicação
```bash
streamlit run Cognos-Molecular.py
```

---

## 🔑 Configuração da Chave de API (Google Gemini)

Para utilizar a capacidade de interpretação por linguagem natural da IA:

1. Obtenha uma API Key no [Google AI Studio](https://aistudio.google.com/).
2. Ao abrir o painel lateral do **Cognos Molecular AI**, insira sua chave no campo **Gemini API Key**.

> **Nota:** O uso da API Key é opcional. Se não for fornecida, a busca por SMILES direto e via CIRpy continuará funcionando normalmente.

---

## 💻 Exemplo de Uso

1. **Busca por Nome:**
   * Selecione o tipo `Nome / Descrição`.
   * Digite `Paracetamol`, `Aspirina` ou `Dipirona`.
   * Clique em **Gerar Estrutura 🧬**.

2. **Entrada de SMILES Corrompido / Hipotético:**
   * Selecione o tipo `SMILES (Raw)`.
   * Insira uma string sintaticamente errada, como: `CC(=M)Nc7ccc(cc5)O`.
   * O motor `MoleculeFactory` acionará as correções de fallback e desenhará a estrutura equivalente aproximada.

3. **Exportação:**
   * Após a renderização, clique no botão **📥 Baixar PNG** para salvar a imagem da estrutura em 600x600 pixels.

---

## 📦 Dependências Principais

| Biblioteca | Função |
| :--- | :--- |
| **Streamlit** | Interface de usuário (Dashboard Web) |
| **RDKit** | Processamento quimiinformático, cálculos e renderização 2D |
| **CIRpy** | Consulta à API da NCI/NIH para conversão de nomes em SMILES |
| **google-generativeai** | SDK para integração com o modelo Google Gemini |


---

## 📄 Licença

Este projeto é distribuído sob a licença **MIT**. Veja o arquivo [`LICENSE`](LICENSE) para mais detalhes.

---

## 📸 Capturas

![Captura de tela 1](Screenshot_1.png)

![Captura de tela 2](Screenshot_2.png)

![Captura de tela 3](Screenshot_3.png)

![Captura de tela 4](Screenshot_4.png)

![Captura de tela 5](Screenshot_5.png)

