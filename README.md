# Cascaded System for Hamiltonian Cycles

A high-performance algorithmic decision engine built from scratch in C++17. This system tackles the NP-complete Hamiltonian cycle problem using a cascaded approach: it first evaluates polynomial conditions and graph theorems, reserving exact search and apex-vertex decomposition only for the most complex instances.

### Stack & Performance
- **Language:** C++17 (Standard Library only, using GCC/Clang bit intrinsics `__builtin_ctzll` / `__builtin_popcountll`)
- **Concurrency:** Multi-threaded evaluation (`std::thread`, `std::atomic`) with per-graph timeout control
- **Benchmark (3,000 ms timeout):** 20,244 graphs evaluated (19,654 unique); 17,674 decided (87.30%) with 100% precision and zero false positives/negatives (2,570 timeouts excluded from precision).

# Sistema en Cascada para Ciclos Hamiltonianos

Un motor de decisión algorítmica de alto rendimiento construido desde cero en C++17. Este sistema resuelve el problema del ciclo hamiltoniano (NP-completo) aplicando un enfoque en cascada: evalúa primero condiciones polinomiales y teoremas de grafos, reservando la búsqueda exacta y la descomposición por vértices ápice solo para las instancias más complejas.

### Características Principales / Key Features
* **C++17 Puro (Zero External Graph Libraries):** Implementación de la matriz de adyacencia, decodificador `.g6` y algoritmos desde cero usando únicamente la biblioteca estándar (e intrínsecas de bits de GCC/Clang).
* **Filtros Estructurales:** Evaluación matemática en tiempo polinomial ($O(1)$ a $O(n^5)$).
* **Descomposición Exacta:** Reducción del grafo mediante conjuntos de corte mínimos y lema del ápice.
* **Precisión Matemática:** 100% de exactitud verificada sobre las 17,674 instancias decididas (87.30% de 20,244 grafos evaluados en paralelo con límite de 3,000 ms; 2,570 excedieron el tiempo límite y fueron excluidas de la métrica de precisión), sin falsos positivos ni falsos negativos.

---
