import networkx
import random
import math


def degree_changes(edges):
    in_changes = {}
    out_changes = {}

    for u, v, k in edges:
        out_changes[u] = out_changes.get(u, 0) + 1
        in_changes[v] = in_changes.get(v, 0) + 1

    return in_changes, out_changes



def flip_edge(Graph: networkx.MultiDiGraph):

   
    node1 = random.choice(list(Graph.nodes()))

    
    edge1 = random.choice(
        list(Graph.out_edges(node1, keys=True))
    )

    node2 = edge1[1]

    
    edge2_candidates = [
        edge for edge in Graph.out_edges(node2, keys=True)
        if edge != edge1
    ]

    edge2 = random.choice(edge2_candidates)
    node3 = edge2[1]

    
    edge3_candidates = [
        edge for edge in Graph.out_edges(node3, keys=True)
        if edge != edge1 and edge != edge2
    ]

    edge3 = random.choice(edge3_candidates)
    node4 = edge3[1]

    old_edges = [edge1, edge2, edge3]

    new_Graph = Graph.copy()

    
    new_Graph.remove_edges_from(old_edges)

    
    key1 = new_Graph.add_edge(node1, node3)
    key2 = new_Graph.add_edge(node3, node2)
    key3 = new_Graph.add_edge(node2, node4)

    new_edges = [
        (node1, node3, key1),
        (node3, node2, key2),
        (node2, node4, key3)
    ]

    
    assert dict(Graph.in_degree()) == dict(new_Graph.in_degree())
    assert dict(Graph.out_degree()) == dict(new_Graph.out_degree())

    return new_Graph, old_edges, new_edges



def create_ring_of_cliques(cliquenumbers: int, cliquesize: int = 5):
    Graph = networkx.MultiDiGraph()
    cliques = []

    for i in range(cliquenumbers):
        clique = networkx.complete_graph(
            cliquesize,
            create_using=networkx.MultiDiGraph
        )

        rename_nodes = {}
        for node in clique.nodes():
            rename_nodes[node] = node + i * cliquesize

        clique = networkx.relabel_nodes(clique, rename_nodes)
        Graph = networkx.compose(Graph, clique)
        cliques.append(list(clique.nodes()))

    for i in range(cliquenumbers):
        first_node = cliques[i][0]
        last_node = cliques[i][-1]
        next_first_node = cliques[(i+1) % cliquenumbers][0]

        Graph.remove_edge(last_node, first_node)
        Graph.add_edge(last_node, next_first_node)

    S = set(range(math.floor(cliquenumbers / 2) * cliquesize))
    T = set(Graph.nodes()) - S

    return Graph, S, T



def flip_edge_at_path(Graph: networkx.MultiDiGraph, path, edge_keys=None):
    node1, node2, node3, node4 = path
    pairs = [(node1, node2), (node2, node3), (node3, node4)]
    old_edges = []

    if edge_keys is not None and len(edge_keys) != 3:
        raise ValueError("Exactly three edge keys are required.")

    for i, (u, v) in enumerate(pairs):
        candidates = [edge for edge in Graph.out_edges(u, keys=True)
                      if edge[1] == v and edge not in old_edges]
        if edge_keys is not None:
            candidates = [edge for edge in candidates if edge[2] == edge_keys[i]]
        if not candidates:
            raise ValueError(f"No unused matching edge: {(u, v)}")
        if len(candidates) > 1:
            raise ValueError(f"Multiple matching edges: {(u, v)}. Specify edge_keys.")
        old_edges.append(candidates[0])

    new_Graph = Graph.copy()
    new_Graph.remove_edges_from(old_edges)

    key1 = new_Graph.add_edge(node1, node3)
    key2 = new_Graph.add_edge(node3, node2)
    key3 = new_Graph.add_edge(node2, node4)

    new_edges = [
        (node1, node3, key1),
        (node3, node2, key2),
        (node2, node4, key3)
    ]

    assert dict(Graph.in_degree()) == dict(new_Graph.in_degree())
    assert dict(Graph.out_degree()) == dict(new_Graph.out_degree())

    return new_Graph, old_edges, new_edges


if __name__ == "__main__":
    Ring_of_cliques, S, T = create_ring_of_cliques(2)
    path = [8, 5, 9, 8]
    new_clique, old, new = flip_edge_at_path(Ring_of_cliques, path)

    print("Old edges:", sorted(old))
    print("New edges:", sorted(new))
    print("Edges after one flip:")
    for u, v, k in new_clique.edges(keys=True):
        print(u, v)
