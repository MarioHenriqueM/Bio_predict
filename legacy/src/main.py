from src.utils.data_loader import DataLoader
from src.services.analyzer import BioAnalyzer
from ml.predictor import ResistancePredictor

def main():
    print("\n" + "="*50)
    print("🧬 BIOPREDICT-PY: SISTEMA DE INTELIGÊNCIA BACTERIANA")
    print("="*50)
    
    # Inicializar ferramentas
    bacteria_list = DataLoader.load_from_json("bacteria_db.json")
    analyzer = BioAnalyzer()
    predictor = ResistancePredictor()

    if not bacteria_list:
        return

    for b in bacteria_list:
        print(f"\n🔬 ESPÉCIME: {b.name.upper()}")
        print(f"   Structure: {b.gram.value} | {b.shape.value}")
        
        # Análises Bioquímicas Tradicionais
        estabilidade = analyzer.calculate_dna_stability(b.gc_content or 0)
        status_termico = analyzer.predict_growth_phase(37.0, b)
        
        print(f"   🧬 Estabilidade DNA: {estabilidade}")
        print(f"   🌡️ Comportamento a 37°C: {status_termico}")

        # --- A CEREJA DO BOLO: INTELIGÊNCIA ARTIFICIAL ---
        prob_resistencia = predictor.predict_probability(b)
        
        # Formatação visual baseada no risco
        alerta = "⚠️ ALTO RISCO" if prob_resistencia > 70 else "✅ BAIXO RISCO"
        
        print(f"   🛡️ Predição de Resistência: {prob_resistencia}% - {alerta}")
        print("-" * 30)
        prob, motivo = predictor.predict_with_explanation(b)

    print(f"   🛡️ Predição de Resistência: {prob}%")
    print(f"   💡 Explicação da IA: {motivo}")

    if prob > 75:
        print("   🚩 RECOMENDAÇÃO: Realizar antibiograma urgente.")
    elif prob > 40:
        print("   ⚠️ ATENÇÃO: Monitorar crescimento em meios seletivos.")
    else:
        print("   ✅ NOTA: Perfil compatível com cepas sensíveis.")

if __name__ == "__main__":
    main()