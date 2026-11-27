# Cascaded System for Hamiltonian Cycles

A high-performance algorithmic decision engine built entirely from scratch in standard C++. This system tackles the NP-complete Hamiltonian cycle problem using a cascaded approach: it first evaluates polynomial conditions and graph theorems, reserving exact search and apex-vertex decomposition only for the most complex instances.

### Stack & Performance
- **Language:** C++ (Standard Library only)
- **Concurrency:** Multi-threaded evaluation (`std::thread`, `std::atomic`)
- **Dataset:** 20,244 graphs processed with 100% precision and zero false positives/negatives.
# Sistema en Cascada para Ciclos Hamiltonianos 

Un motor de decisión algorítmica de alto rendimiento construido 100% desde cero en C++ estándar. Este sistema resuelve el problema del ciclo hamiltoniano (NP-completo) aplicando un enfoque en cascada: evalúa primero condiciones polinomiales y teoremas de grafos, reservando la búsqueda exacta y la descomposición por vértices ápice solo para las instancias más complejas.

### Características Principales / Key Features
* **C++ Puro (Zero Dependencies):** Implementación de la matriz de adyacencia, decodificador `.g6` y algoritmos desde cero, sin utilizar bibliotecas de grafos externas.
* **Filtros Estructurales:** Evaluación matemática en tiempo polinomial ($O(1)$ a $O(n^4)$).
* **Descomposición Exacta:** Reducción del grafo mediante conjuntos de corte mínimos y lema del ápice.
* **Precisión Matemática:** 100% de exactitud verificada en un conjunto de pruebas concurrente de 20,244 grafos.

---
