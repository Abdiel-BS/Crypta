"""
Deteccion de bolsillos cripticos sin sesgo previo.

El principio que gobierna todo el subpaquete: NINGUN detector recibe una lista
de residuos. Los cuatro barren la proteina completa en cada frame y devuelven las
cavidades que encuentran, con sus residuos de revestimiento como SALIDA, no como
entrada. Los `target_sets` del config se usan solo despues, para medir cuanto
solapa lo detectado con lo que se esperaba.

Los cuatro metodos ven cosas distintas a proposito, y el consenso es informativo
justamente por eso:

  mdpocket     alpha-spheres de Voronoi sobre el ensemble completo. Produce un
               mapa de densidad de "cuanto tiempo hay cavidad aqui", que es la
               definicion operativa de bolsillo criptico: un sitio que existe
               parte del tiempo. Es el metodo de referencia de la literatura.

  pocketminer  red neuronal geometrica que puntua cada residuo por su
               probabilidad de participar en un bolsillo criptico. No mide
               geometria: reconoce patrones aprendidos de pares de estructuras
               apo/holo. Ve sitios que aun no estan abiertos, que es justo lo
               que los metodos geometricos no pueden ver.

  grid         rejilla de sondas con criterio de enterramiento. Detector
               geometrico explicito y auditable: cada parametro tiene un
               significado fisico directo y se puede ajustar sabiendo que se
               cambia. Sirve de control de los otros dos.

  voronoi      teselacion de Delaunay del interior. Encuentra huecos ENTERRADOS
               que los metodos de superficie pueden perderse, porque no depende
               de que la cavidad tenga boca.

Una cavidad que ven varios metodos independientes es un resultado; una que ve
solo uno es una hipotesis que hay que mirar a mano.
"""
from .base import Cavity, DetectionResult, FrameSampler, write_reference_pdb
from .consensus import Consensus

__all__ = ["Cavity", "DetectionResult", "FrameSampler", "Consensus",
           "write_reference_pdb"]
