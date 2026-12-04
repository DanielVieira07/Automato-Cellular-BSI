import numpy as np
from abc import ABC, abstractmethod
from enum import IntEnum


# --- 1. O MODELO DE ESTADOS ---
class EstadoTumor(IntEnum):
    VAZIA = 0
    PROLIFERATIVA = 1
    NECROTICA = 2


# --- 2. A INTERFACE DE REGRAS (STRATEGY PATTERN) ---
class RegraCA(ABC):
    """Classe base abstrata. Qualquer nova regra biológica deve herdar daqui."""
    
    @abstractmethod
    def aplicar(self, estado_atual: int, vizinhos: np.ndarray) -> int:
        """
        Recebe o estado atual de uma célula e a lista de estados dos seus vizinhos.
        Retorna o novo estado desta célula para o próximo ciclo (tick).
        """
        pass


# --- 3. A IMPLEMENTAÇÃO DA REGRA BIOLÓGICA ---
class RegraCrescimentoTumoral(RegraCA):
    def __init__(self, prob_proliferacao: float = 0.6, limite_necrose: int = 7):
        self.prob_proliferacao = prob_proliferacao
        self.limite_necrose = limite_necrose

    def aplicar(self, estado_atual: int, vizinhos: np.ndarray) -> int:
        # Conta quantos vizinhos são qualquer tipo de tumor
        vizinhos_tumor = np.sum((vizinhos == EstadoTumor.PROLIFERATIVA) | 
                                (vizinhos == EstadoTumor.NECROTICA))
        
        # Lógica para Célula VAZIA (Pode ser invadida)
        if estado_atual == EstadoTumor.VAZIA:
            vizinhos_proliferativos = np.sum(vizinhos == EstadoTumor.PROLIFERATIVA)
            if vizinhos_proliferativos > 0:
                if np.random.rand() < self.prob_proliferacao:
                    return EstadoTumor.PROLIFERATIVA
            return EstadoTumor.VAZIA
            
        # Lógica para Célula PROLIFERATIVA (Pode sofrer necrose)
        elif estado_atual == EstadoTumor.PROLIFERATIVA:
            if vizinhos_tumor >= self.limite_necrose:
                return EstadoTumor.NECROTICA
            return EstadoTumor.PROLIFERATIVA
            
        # Lógica para Célula NECRÓTICA (Estado terminal)
        elif estado_atual == EstadoTumor.NECROTICA:
            return EstadoTumor.NECROTICA
            
        return estado_atual


# --- 4. O MOTOR DE SIMULAÇÃO (ENGINE/CONTEXT) ---
class SimuladorCA:
    """Gerencia a matriz e o loop de tempo. Desacoplado da regra biológica."""
    
    def __init__(self, tamanho: int, regra: RegraCA):
        self.tamanho = tamanho
        self.regra = regra  # Injeção de Dependência da regra!
        self.grade = np.zeros((tamanho, tamanho), dtype=int)
        
    def inicializar_centro(self, estado_inicial: int):
        centro = self.tamanho // 2
        self.grade[centro, centro] = estado_inicial

    def _obter_vizinhos(self, x: int, y: int) -> np.ndarray:
        """Retorna os vizinhos usando Vizinhança de Moore (8 direções), respeitando as bordas."""
        x_min, x_max = max(0, x-1), min(self.tamanho, x+2)
        y_min, y_max = max(0, y-1), min(self.tamanho, y+2)
        
        # Extrai o pedaço da matriz 3x3 (ou menor nas bordas) e remove a própria célula
        vizinhanca = self.grade[x_min:x_max, y_min:y_max].flatten()
        # Temos que encontrar o índice da própria célula (x,y) no array achatado para removê-la
        # Uma forma simples é subtrair o valor atual
        return np.delete(vizinhanca, vizinhanca.tolist().index(self.grade[x, y]))

    def tick(self):
        """Avança a simulação em um passo de tempo."""
        nova_grade = np.zeros_like(self.grade)
        
        for x in range(self.tamanho):
            for y in range(self.tamanho):
                estado_atual = self.grade[x, y]
                vizinhos = self._obter_vizinhos(x, y)
                
                # O simulador não sabe NADA sobre biologia, ele apenas delega para a Regra
                nova_grade[x, y] = self.regra.aplicar(estado_atual, vizinhos)
                
        self.grade = nova_grade



# --- 5. EXECUÇÃO (CLIENT) ---
if __name__ == "__main__":
    # 1. Instanciamos a regra (podemos trocar parâmetros facilmente aqui)
    regra_tumor = RegraCrescimentoTumoral(prob_proliferacao=0.6, limite_necrose=7)
    
    # 2. Injetamos a regra no simulador
    simulador = SimuladorCA(tamanho=100, regra=regra_tumor)
    simulador.inicializar_centro(EstadoTumor.PROLIFERATIVA)
    
    # 3. Rodamos o loop
    passos = 50
    for i in range(passos):
        simulador.tick()
        
   