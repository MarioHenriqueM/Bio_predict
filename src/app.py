import streamlit as st
from src.models.bacteria import Bacteria, GramType, BacterialShape
from src.services.analyzer import BioAnalyzer
from ml.predictor import ResistancePredictor

# Configuração da página
st.set_page_config(page_title="BioPredict AI", page_icon="🔬", layout="wide")

def main():
    st.title("🔬 BioPredict AI: Inteligência Bacteriana")
    st.markdown("---")

    # Sidebar - Entrada de Dados
    st.sidebar.header("📝 Parâmetros do Espécime")
    name = st.sidebar.text_input("Nome da Bactéria", "Escherichia coli")
    gram = st.sidebar.selectbox("Tipo de Gram", list(GramType))
    shape = st.sidebar.selectbox("Formato", list(BacterialShape))
    
    st.sidebar.subheader("Condições Bioquímicas")
    temp = st.sidebar.slider("Temperatura Ideal (°C)", 0.0, 100.0, 37.0)
    ph = st.sidebar.slider("pH Ideal", 0.0, 14.0, 7.0)
    gc = st.sidebar.number_input("Conteúdo GC (%)", 0.0, 100.0, 50.0)

    # Instanciar a Bactéria
    b = Bacteria(name, gram, shape, temp, ph, gc)
    
    # Colunas para Resultados
    col1, col2 = st.columns(2)

    with col1:
        st.header("📊 Análise Bioquímica")
        analyzer = BioAnalyzer()
        
        st.metric("Estabilidade DNA", analyzer.calculate_dna_stability(gc))
        
        status_termico = analyzer.predict_growth_phase(37.0, b)
        st.info(f"Comportamento a 37°C: {status_termico}")
        
        # Simulação de crescimento
        st.subheader("Cinética de Crescimento")
        g_time = analyzer.calculate_doubling_time(100, 10000, 5.0)
        st.write(f"Tempo de geração estimado: **{g_time} horas**")

    with col2:
        st.header("🧠 Predição de IA")
        predictor = ResistancePredictor()
        
        prob, motivo = predictor.predict_with_explanation(b)
        
        # Gauge de Risco
        st.write(f"**Probabilidade de Resistência a Antibióticos**")
        st.progress(prob / 100)
        
        if prob > 70:
            st.error(f"Risco Crítico: {prob}%")
        elif prob > 40:
            st.warning(f"Risco Moderado: {prob}%")
        else:
            st.success(f"Risco Baixo: {prob}%")
            
        st.write(f"💡 **Justificativa da IA:** {motivo}")

    st.markdown("---")
    st.caption("BioPredict-Py v1.0 - Desenvolvido para Bioquímica Computacional.")

if __name__ == "__main__":
    main()