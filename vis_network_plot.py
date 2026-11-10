import pandas as pd
import networkx as nx
from pyvis.network import Network

# 1. Пример данных: Результаты анализа обогащения (название пути, p-value, список генов)
enrichment_data = [
    {"pathway": "T-cell activation", "p_value": 0.001, "genes": {"CD4", "CD8", "LCK", "ZAP70", "FYN"}},
    {"pathway": "B-cell receptor signaling", "p_value": 0.005, "genes": {"CD19", "BLNK", "SYK", "LYN", "FYN"}},
    {"pathway": "Immune response", "p_value": 0.0001, "genes": {"CD4", "CD8", "CD19", "IL2", "TNF"}},
    {"pathway": "Glycolysis", "p_value": 0.02, "genes": {"HK1", "GPI", "PFKM", "ALDOA"}},
    {"pathway": "Pyruvate metabolism", "p_value": 0.04, "genes": {"LDHA", "PDHA1", "DLAT", "HK1"}}
]

# Создаем граф NetworkX
G = nx.Graph()

# 2. Добавляем узлы (Пути)
for item in enrichment_data:
    # Размер узла зависит от значимости (-log10 от p-value)
    import math
    node_size = -math.log10(item["p_value"]) * 10
    
    # Цвет: например, красный для иммунных процессов, синий для метаболизма
    color = "#ff7f0e" if "cell" in item["pathway"] or "Immune" in item["pathway"] else "#1f77b4"
    
    G.add_node(
        item["pathway"], 
        size=node_size, 
        color=color, 
        title=f"P-value: {item['p_value']}<br>Genes: {', '.join(item['genes'])}"
    )

# 3. Добавляем ребра на основе пересечения генов (Jaccard Index)
for i in range(len(enrichment_data)):
    for j in range(i + 1, len(enrichment_data)):
        path1 = enrichment_data[i]
        path2 = enrichment_data[j]
        
        # Считаем пересечение
        intersection = path1["genes"].intersection(path2["genes"])
        union = path1["genes"].union(path2["genes"])
        jaccard_index = len(intersection) / len(union)
        
        # Если пересечение значимо (порог > 0.1), создаем связь
        if jaccard_index > 0.1:
            G.add_edge(
                path1["pathway"], 
                path2["pathway"], 
                value=jaccard_index * 10, # Толщина линии
                title=f"Shared genes: {', '.join(intersection)} (Jaccard: {jaccard_index:.2f})"
            )

# 4. Визуализация с помощью PyVis (vis.js под капотом)
nt = Network(height="600px", width="100%", bgcolor="#222222", font_color="white", notebook=False)
nt.from_nx(G)

# Включаем физику (динамическое расталкивание узлов) и панель настроек (опционально)
nt.toggle_physics(True)
nt.show_buttons(filter_=['physics'])

# Сохраняем в интерактивный HTML файл
nt.save_graph("enrichment_network.html")
print("Сеть успешно сохранена в файл enrichment_network.html. Откройте его в любом браузере!")
import matplotlib.pyplot as plt

# ... (ваш предыдущий код создания графа G остается без изменений) ...

# Задаем размер фигуры
plt.figure(figsize=(10, 8))

# Получаем атрибуты узлов для визуализации (размеры и цвета)
node_sizes = [nx.get_node_attributes(G, 'size')[node] * 10 for node in G.nodes()]
node_colors = [nx.get_node_attributes(G, 'color')[node] for node in G.nodes()]

# Получаем толщину ребер
edge_widths = [G[u][v]['value'] for u, v in G.edges()]

# Рассчитываем позиции узлов (layout)
pos = nx.spring_layout(G, seed=42)

# Рисуем граф
nx.draw_networkx_nodes(G, pos, node_size=node_sizes, node_color=node_colors, alpha=0.9)
nx.draw_networkx_edges(G, pos, width=edge_widths, edge_color="gray", alpha=0.6)
nx.draw_networkx_labels(G, pos, font_size=10, font_weight="bold")

# Скрываем оси и сохраняем картинку
plt.axis('off')
plt.tight_layout()
plt.savefig("enrichment_network.png", dpi=300, bbox_inches='tight')
print("Статичная картинка успешно сохранена в файл enrichment_network.png!")

