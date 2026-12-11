import networkx 
import random
import math
import matplotlib.pyplot as plt
import numpy
from itertools import combinations
import csv
import json
import pandas as pd
from fractions import Fraction
from math import isclose
import time
from scipy.stats import t


def create_directed_ring_of_cliques(cliquenumbers: int, cliquesize: int = 5):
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


def directed_to_undirected(Graph):
    "Preserve every arc as a separate undirected edge, including loops."
    result = networkx.MultiGraph()
    result.add_nodes_from(Graph.nodes())
    for u, v, k in Graph.edges(keys=True):
        result.add_edge(u, v)
    assert dict(result.degree()) == dict(Graph.degree())
    assert result.number_of_edges() == Graph.number_of_edges()
    return result


def create_ring_of_cliques(cliquenumbers, cliquesize=5):
    Graph, S, T = create_directed_ring_of_cliques(cliquenumbers, cliquesize)
    return directed_to_undirected(Graph), S, T


def random_sets(Graph:networkx.MultiDiGraph):
    S = []
    T = []
    for node in Graph:
        if random.random() < 0.5:
            S.append(node)
        else:
            T.append(node)
    return S,T


def incidences(Graph, node):
    # Orient each incidence away from node; loops have two incidences.
    result = []
    for u, v, k in Graph.edges(node, keys=True):
        result.append((u, v, k))
        if u == v:
            result.append((u, v, k))
    return result


def edge_identity(edge):
    u, v, k = edge
    return frozenset((u, v)), k


def flip_edge(Graph: networkx.MultiGraph):
    """Multigraph extension of Giakkoupis Definition 11 (not the paper's theorem).

    Uniform central edge and orientation (via incidences on a regular graph).
    First outer incidence sampled without conditioning; central edge -> no-op.
    Second outer incidence sampled excluding both already selected physical edges.
    New loops and parallel edges allowed. Central edge stays unchanged.
    """
    a = random.choice(list(Graph.nodes()))
    central = random.choice(incidences(Graph, a))
    b = central[1]
    first = random.choice(incidences(Graph, a))
    if edge_identity(first) == edge_identity(central) or a == b:
        return Graph.copy(), [], []
    excluded = {edge_identity(central), edge_identity(first)}
    candidates = [e for e in incidences(Graph, b) if edge_identity(e) not in excluded]
    if not candidates:
        return Graph.copy(), [], []
    second = random.choice(candidates)
    ap, bp = first[1], second[1]
    old_edges = [first, second]
    result = Graph.copy()
    result.remove_edges_from(old_edges)
    k1 = result.add_edge(a, bp)
    k2 = result.add_edge(b, ap)
    new_edges = [(a, bp, k1), (b, ap, k2)]
    assert dict(Graph.degree()) == dict(result.degree())
    assert result.number_of_edges() == Graph.number_of_edges()
    return result, old_edges, new_edges


def degree_changes(edges):
    degrees = {}
    for u, v, k in edges:
        degrees[u] = degrees.get(u, 0) + 1
        degrees[v] = degrees.get(v, 0) + 1
    return degrees


def cut_size(S, T, Graph):
    return sum((u in S and v in T) or (v in S and u in T)
               for u, v, k in Graph.edges(keys=True))


def cut_strain(S, T, Graph):
    S, T = set(S), set(T)
    neighbours_S, neighbours_T = {}, {}
    strain = 0.0
    for node in Graph.nodes:
        edges = incidences(Graph, node)
        x = sum(v in S for u, v, k in edges)
        y = sum(v in T for u, v, k in edges)
        degree = Graph.degree(node)
        assert degree > 0 and x + y == degree
        neighbours_S[node], neighbours_T[node] = x, y
        strain += (x / degree) * (y / degree)
    return strain, neighbours_S, neighbours_T


def flip_chain_simulation_for_changes(Graph, S, T, rounds, samples=1000):

    cut_strain_mean = []
    expected_changes = []

    current_Graph = Graph

    for i in range(rounds + 1):

        
        print(i)
            # Tatsächlicher Cut Strain
        strain, _, _ = cut_strain(S, T, current_Graph)

        cut_strain_mean.append(strain)

            # Erwartete Veränderung durch den nächsten Flip
        expected_change = expected_cut_strain_change(
            current_Graph, S, T, samples
            )

        expected_changes.append(expected_change)

        # Nächsten tatsächlichen Flip durchführen
        if i < rounds:
            current_Graph, _, _ = flip_edge(current_Graph)

    return cut_strain_mean, expected_changes


def expected_cut_strain_change(Graph, S, T, samples=1000):

    # Cut Strain vor dem Flip
    current_strain, _, _ = cut_strain(S, T, Graph)

    changes = []

    for i in range(samples):

        # Ein zufälliger Flip vom gleichen Ausgangsgraphen
        next_Graph, _, _ = flip_edge(Graph)

        # Cut Strain nach dem Flip
        next_strain, _, _ = cut_strain(S, T, next_Graph)

        changes.append(next_strain - current_strain)

    # Durchschnittliche Veränderung
    return numpy.mean(changes)


def expected_cut_strain_change_in_and_out(
        Graph, S, T, samples=10000):

    current_strain, current_S, current_T = (
        cut_strain(S, T, Graph)
    )

    changes_S = []
    changes_T = []
    changes_interaction = []
    changes_strain = []

    for i in range(samples):

        next_Graph, _, _ = flip_edge(Graph)

        strain, next_S, next_T = cut_strain(
            S, T, next_Graph
        )

        contribution_S = 0
        contribution_T = 0
        contribution_interaction = 0

        for node in Graph.nodes:

            delta_S = (
                next_S[node] - current_S[node]
            )

            delta_T = (
                next_T[node] - current_T[node]
            )

            degree = Graph.degree(node)

            contribution_S += (current_T[node] * delta_S) / degree**2

            contribution_T += (current_S[node] * delta_T) / degree**2

            contribution_interaction += (delta_S * delta_T) / degree**2

        actual_change = strain - current_strain

        # Kontrolle der mathematischen Zerlegung
        assert math.isclose(
            actual_change,
            contribution_S
            + contribution_T
            + contribution_interaction,
            abs_tol=1e-12
        )

        changes_S.append(contribution_S)
        changes_T.append(contribution_T)
        changes_interaction.append(
            contribution_interaction
        )
        changes_strain.append(actual_change)

    expected_S = numpy.mean(changes_S)
    expected_T = numpy.mean(changes_T)

    expected_interaction = numpy.mean(
        changes_interaction
    )

    expected_total = numpy.mean(changes_strain)

    return (expected_total, expected_S, expected_T, expected_interaction)


def generate_all_cuts(Graph: networkx.MultiGraph):
    nodes = list(Graph.nodes())
    n = len(nodes)

    fixed_node = nodes[0]
    remaining_nodes = nodes[1:]

    for size in range(n):
        for combination in combinations(remaining_nodes, size):

            S = {fixed_node, *combination}
            T = set(nodes) - S

            if T:
                yield S, T


def search_easteregg(
    Graph: networkx.MultiGraph,
    rounds=200,
    samples=1000,
    max_positive=120,
    max_cuts=None
):
    original_Graph = Graph.copy()
    tested_cuts = 0
    max_number_neg_averages = 0

    for S, T in generate_all_cuts(original_Graph):
        if len(S) < 3 or len(T) < 3:
            continue
        # Filter cuts by cut size (twice directed threshold)
        initial_strain, _, _ = cut_strain(S, T, original_Graph)

        initial_cut_size = cut_size(S, T, original_Graph)

        if initial_cut_size < 15 * min(len(S), len(T)):
            continue

        tested_cuts += 1

        current_Graph = original_Graph.copy()
        positive_count = 0
        neg_rounds = 0
        
        expected_changes = []
        actual_strains = [initial_strain]
        flip_history = []

        print(f"Testing cut {tested_cuts}: initial strain = {initial_strain:.4f}")

        for step in range(rounds):

            if tested_cuts == 1000:
                print("Maximum negatives:", max_number_neg_averages)
                return 0
            # Estimate expected one-step change from current graph
            average = expected_cut_strain_change(
                current_Graph, S, T, samples
            )

            expected_changes.append(float(average))

            # Allow up to max_positive nonnegative estimates
            if average >= 0:
                positive_count += 1
            neg_rounds += 1
            if positive_count > max_positive:
                if neg_rounds > max_number_neg_averages:
                    max_number_neg_averages = neg_rounds
                break
            
            # Perform one actual flip
            current_Graph, old_edges, new_edges = flip_edge(
                current_Graph
            )

            flip_history.append({
                "step": step + 1,
                "removed_edges": sorted(old_edges),
                "added_edges": sorted(new_edges)
            })

            # Record actual strain after the flip
            strain, _, _ = cut_strain(S, T, current_Graph)
            actual_strains.append(float(strain))
        
        # Successful cut: all 200 steps completed
        if len(flip_history) == rounds:

            result = {
                "original_graph": original_Graph.copy(),
                "final_graph": current_Graph.copy(),
                "S": S.copy(),
                "T": T.copy(),
                "initial_strain": initial_strain,
                "expected_changes": expected_changes,
                "actual_strains": actual_strains,
                "flip_history": flip_history,
                "positive_count": positive_count,
                "negative_count": rounds - positive_count,
                "tested_cuts": tested_cuts
            }

            print("\nSUCCESS: Suitable cut found!")
            print("S:", S)
            print("T:", T)
            print("Initial strain:", initial_strain)
            print("Negative estimates:", rounds - positive_count)
            print("Nonnegative estimates:", positive_count)
            

            return result

        if max_cuts is not None and tested_cuts >= max_cuts:
            break

    print("No suitable cut found.")
    return None


def flip_specific_edges(Graph: networkx.MultiGraph, old_edges, new_edges):
    # Work on a copy so invalid histories cannot partially modify Graph.
    result = Graph.copy()
    for u, v, k in old_edges:
        if not result.has_edge(u, v, k):
            raise ValueError(f"Missing edge: {(u, v, k)}")
        result.remove_edge(u, v, k)
    for u, v, k in new_edges:
        if result.has_edge(u, v, k):
            raise ValueError(f"Duplicate edge key: {(u, v, k)}")
        result.add_edge(u, v, key=k)
    if dict(result.degree()) != dict(Graph.degree()):
        raise ValueError("Flip changes degrees")
    return result


def project_directed_history(filename):
    """Yield (step, undirected graph, S, T) for each saved directed state.
    Replays directed history, NOT independent undirected flips.
    """
    with open(filename, encoding="utf-8") as file:
        data = json.load(file)
    directed = networkx.MultiDiGraph()
    directed.add_nodes_from(data["original_nodes"])
    directed.add_edges_from(tuple(e) for e in data["original_edges"])
    S, T = set(data["S"]), set(data["T"])
    yield 0, directed_to_undirected(directed), S, T
    for step, flip in enumerate(data["flip_history"], 1):
        for u, v, k in flip["removed_edges"]:
            directed.remove_edge(u, v, k)
        for u, v, k in flip["added_edges"]:
            if directed.has_edge(u, v, k):
                raise ValueError("Duplicate directed edge key")
            directed.add_edge(u, v, key=k)
        yield step, directed_to_undirected(directed), S, T


def load_history(filename=".json"):
    with open(filename, encoding="utf-8") as file:
        data = json.load(file)
    Graph = networkx.MultiGraph()
    Graph.add_nodes_from(data["original_nodes"])
    for u, v, k in data["original_edges"]:
        if Graph.has_edge(u, v, k):
            raise ValueError("Duplicate initial edge key")
        Graph.add_edge(u, v, key=k)
    return Graph, set(data["S"]), set(data["T"]), data["flip_history"]


def replay_flip_history(Graph, S, T, flip_history, samples= 10000):

        current_Graph = Graph.copy()

        cut_strain_means = []
        expected_changes = []
        
    # Replay recorded flips
        for step in range(len(flip_history) + 1):
            
            if step == 60:
                for u,v,k in current_Graph.edges:
                    print(u,v)
        # Actual mean cut strain
            strain, _, _ = cut_strain(S, T, current_Graph)
            cut_strain_means.append(float(strain))
            
        # Expected change in mean cut strain
            expected_change = expected_cut_strain_change(
                current_Graph, S, T, samples
            )
            expected_changes.append(float(expected_change))

        # No further flip after the last state
            if step == len(flip_history):
                break

        # Replay the next recorded flip
            flip = flip_history[step]

            old_edges = [
                tuple(edge) for edge in flip["removed_edges"]
        ]

            new_edges = [
                tuple(edge) for edge in flip["added_edges"]
        ]

            current_Graph = flip_specific_edges(current_Graph, old_edges, new_edges)

        return current_Graph, cut_strain_means, expected_changes


def plot_expected_changes(
        filename,
        step=89, repetitions=20, samples=10000):

    current_Graph = None

    for current_step, Graph, S, T in project_directed_history(filename):

        if current_step == step:
            current_Graph = Graph
            break

    if current_Graph is None:
        raise ValueError(
            "Step liegt außerhalb der Flip-History."
        )

    expected_S = []
    expected_T = []
    expected_interaction = []
    expected_total = []

    for i in range(repetitions):

        strain, contribution_S, contribution_T, interaction = (
            expected_cut_strain_change_in_and_out(
                current_Graph, S, T, samples
            )
        )

        expected_S.append(contribution_S)
        expected_T.append(contribution_T)
        expected_interaction.append(interaction)
        expected_total.append(strain)

        print(f"Durchlauf {i + 1}/{repetitions}")

    x = range(1, repetitions + 1)

    plt.figure(figsize=(12, 6))

    plt.plot(
        x, expected_S,
        color="blue",
        label="Expected S Contribution"
    )

    plt.plot(
        x, expected_T,
        color="orange",
        label="Expected T Contribution"
    )

    plt.plot(
        x, expected_interaction,
        color="purple",
        label="Expected Interaction"
    )

    plt.plot(
        x, expected_total,
        color="green",
        label="Expected Total Strain Change"
    )

    plt.axhline(
        0, color="black",
        linestyle="--", linewidth=0.8
    )

    plt.xlabel("Durchlauf")
    plt.ylabel("Expected Contribution")
    plt.title(
        f"Expected Cut Strain Decomposition – Step {step}"
    )

    plt.legend()
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.show()

    return (
        expected_total,
        expected_S,
        expected_T,
        expected_interaction
    )

def replay_directed_history(filename, samples=10000):

    cut_strain_means = []
    expected_changes = []

    for step, Graph, S, T in project_directed_history(filename):

        print(f"Step: {step}")

        # Actual cut strain
        strain, _, _ = cut_strain(S, T, Graph)
        cut_strain_means.append(float(strain))

        # Expected cut strain change
        # Using the undirected flip operation
        expected_change = expected_cut_strain_change(
            Graph, S, T, samples
        )

        expected_changes.append(float(expected_change))

    return Graph, cut_strain_means, expected_changes


def convergance_analysis(
Graph, S, T,
chains=30,
rounds=5000,
samples=2000,
measurement_interval=50
):

    # Messzeitpunkte festlegen
    steps = list(range(0, rounds + 1, measurement_interval))

    # Speicher für die Ergebnisse aller Chains
    all_strains = numpy.zeros((chains, len(steps)))
    all_expected_changes = numpy.zeros((chains, len(steps)))

    start_time = time.perf_counter()

    total_measurements = chains * len(steps)
    completed_measurements = 0

    # Unabhängige Flip-Chains
    for chain in range(chains):

        # Jede Chain startet beim ursprünglichen Graphen
        current_Graph = Graph.copy()

        measurement_index = 0

        print(f"\nStarting chain {chain + 1}/{chains}")

        for step in range(rounds + 1):

            # Nur alle 50 Flips messen
            if step % measurement_interval == 0:

                # Tatsächlicher Cut Strain
                strain, _, _ = cut_strain(
                    S, T, current_Graph
                )

                # Erwartete Cut-Strain-Veränderung
                expected_change = expected_cut_strain_change(
                    current_Graph, S, T, samples
                )

                # Ergebnisse speichern
                all_strains[chain, measurement_index] = strain

                all_expected_changes[
                    chain, measurement_index
                ] = expected_change

                measurement_index += 1
                completed_measurements += 1

                # Laufzeit und geschätzte Restlaufzeit
                elapsed = time.perf_counter() - start_time

                average_time = (
                    elapsed / completed_measurements
                )

                remaining_time = average_time * (
                    total_measurements
                    - completed_measurements
                )

                print(
                    f"Chain {chain + 1}/{chains} | "
                    f"Step {step}/{rounds} | "
                    f"Strain: {strain:.6f} | "
                    f"Expected change: {expected_change:.8f} | "
                    f"Remaining: {remaining_time / 3600:.2f} h"
                )

            # Tatsächlichen Flip durchführen
            if step < rounds:

                current_Graph, _, _ = flip_edge(
                    current_Graph
                )

    # Mittelwerte über alle Chains
    mean_strains = numpy.mean(
        all_strains, axis=0
    )

    mean_expected_changes = numpy.mean(
        all_expected_changes, axis=0
    )

    # Standardabweichungen
    std_strains = numpy.std(
        all_strains, axis=0, ddof=1
    )

    std_expected_changes = numpy.std(
        all_expected_changes, axis=0, ddof=1
    )

    # Standardfehler
    se_strains = std_strains / numpy.sqrt(chains)

    se_expected_changes = (
        std_expected_changes / numpy.sqrt(chains)
    )

    # 95%-Konfidenzintervalle
    critical_value = t.ppf(0.975, df=chains - 1)

    ci_strains = critical_value * se_strains

    ci_expected_changes = (
        critical_value * se_expected_changes
    )

    # Ergebnisse aller Chains speichern
    with open(
        "convergance_undirected_individual_chains.csv",
        "w",
        newline=""
    ) as file:

        writer = csv.writer(file)

        writer.writerow([
            "chain",
            "step",
            "actual_strain",
            "expected_change"
        ])

        for chain in range(chains):

            for i, step in enumerate(steps):

                writer.writerow([
                    chain + 1,
                    step,
                    all_strains[chain, i],
                    all_expected_changes[chain, i]
                ])

    # Zusammengefasste Ergebnisse speichern
    results = pd.DataFrame({

        "step": steps,

        "mean_strain": mean_strains,
        "std_strain": std_strains,

        "strain_ci_lower":
            mean_strains - ci_strains,

        "strain_ci_upper":
            mean_strains + ci_strains,

        "mean_expected_change":
            mean_expected_changes,

        "std_expected_change":
            std_expected_changes,

        "expected_ci_lower":
            mean_expected_changes - ci_expected_changes,

        "expected_ci_upper":
            mean_expected_changes + ci_expected_changes
    })

    results.to_csv(
        "convergance_undirected_summary.csv",
        index=False
    )

    # PLOT 1: Erwartete Cut-Strain-Veränderung

    plt.figure(figsize=(14, 7))

    for chain in range(chains):

        plt.plot(
            steps,
            all_expected_changes[chain],
            color="grey",
            alpha=0.2,
            linewidth=0.8,
            label="Individual chains" if chain == 0 else None
        )

    plt.fill_between(
        steps,
        mean_expected_changes - ci_expected_changes,
        mean_expected_changes + ci_expected_changes,
        color="blue",
        alpha=0.2,
        label="95% confidence interval"
    )

    plt.plot(
        steps,
        mean_expected_changes,
        color="blue",
        linewidth=2,
        label="Mean expected change"
    )

    plt.axhline(
        0,
        color="black",
        linestyle="--",
        linewidth=1
    )

    plt.xlabel("Flip step")
    plt.ylabel("Expected cut strain change")
    plt.title("Convergence of Expected Cut Strain Change")
    plt.legend()
    plt.grid(alpha=0.2)
    plt.tight_layout()

    plt.savefig(
        "convergance_undirected_expected_change.png",
        dpi=300
    )

    # PLOT 2: Tatsächlicher Cut Strain

    plt.figure(figsize=(14, 7))

    for chain in range(chains):

        plt.plot(
            steps,
            all_strains[chain],
            color="grey",
            alpha=0.2,
            linewidth=0.8,
            label="Individual chains" if chain == 0 else None
        )

    plt.fill_between(
        steps,
        mean_strains - ci_strains,
        mean_strains + ci_strains,
        color="blue",
        alpha=0.2,
        label="95% confidence interval"
    )

    plt.plot(
        steps,
        mean_strains,
        color="blue",
        linewidth=2,
        label="Mean actual cut strain"
    )

    plt.xlabel("Flip step")
    plt.ylabel("Actual cut strain")
    plt.title("Convergence of Actual Cut Strain")
    plt.legend()
    plt.grid(alpha=0.2)
    plt.tight_layout()

    plt.savefig(
        "convergance_undirected_actual_strain.png",
        dpi=300
    )

    total_time = time.perf_counter() - start_time

    print("\nConvergence analysis completed.")
    print(f"Total runtime: {total_time / 3600:.2f} hours")

    plt.show()

    return results, all_strains, all_expected_changes


if __name__ == "__main__":
    search = False


    Graph, S, T = create_ring_of_cliques(5,16)
    if search == True:
        for i in range(200):
            Graph, _, _ = flip_edge(Graph)
        result = search_easteregg(Graph)

        #strain, expected_changes = flip_chain_simulation_for_changes(Graph, S, T,rounds=300,samples=1000)
        if result is not None and result != 0:

            # Save initial graph, cut and flip sequence
            documentation = {
                "original_nodes": list(result["original_graph"].nodes()),
                "original_edges": [
                    list(edge)
                    for edge in result["original_graph"].edges(keys=True)
                ],
                "S": sorted(result["S"]),
                "T": sorted(result["T"]),
                "initial_strain": result["initial_strain"],
                "cut_strain_definition": "undirected_incidence",
                "flip_history": result["flip_history"]
            }

            with open("found_cut_multigraph_undirected_200flips.json", "w", encoding="utf-8") as file:
                json.dump(documentation, file, indent=2)

            # Save strain development
            with open("strain_development_multigraph_undirected_200flips.csv", "w", newline="") as file:
                writer = csv.writer(file)

                writer.writerow([
                    "step",
                    "actual_strain_before_flip",
                    "estimated_expected_change",
                    "actual_strain_after_flip"
                ])

                for i in range(len(result["expected_changes"])):
                    writer.writerow([
                        i + 1,
                        result["actual_strains"][i],
                        result["expected_changes"][i],
                        result["actual_strains"][i + 1]
                    ])

            #Plot expected one-step changes
            plt.figure(figsize=(10, 5))
            plt.plot(
                range(1, len(result["expected_changes"]) + 1),
                result["expected_changes"],
                label="Estimated expected change"
            )
            plt.axhline(0, color="black", linestyle="--")
            plt.xlabel("Flip step")
            plt.ylabel("Expected change in cut strain")
            plt.title("Expected cut strain change over 200 flips")
            plt.legend()
            plt.tight_layout()
            plt.show()


    Replay = False


    if Replay == True:
        Graph, S, T, flip_history = load_history()
        new_Graph, replay_cut_strain, replay_expected_changes = replay_flip_history(Graph, S, T, flip_history)

        #print("Expected:" ,replay_expected_changes)
        #print("Actual:",replay_cut_strain)

        plt.figure(figsize=(10, 5))
        plt.plot(
                range(len(replay_cut_strain)),
                replay_cut_strain,
                label="Actual strain"
            )
        plt.axhline(0, color="black", linestyle="--")
        plt.xlabel("Flip step")
        plt.ylabel("Actual cut strain")
        plt.title("Actual cut strain change over 200 flips")
        plt.legend()
        plt.tight_layout()
        plt.show()


        plt.figure(figsize=(10, 5))
        plt.plot(
                range(len(replay_expected_changes)),
                replay_expected_changes,
                label="Estimated expected change"
            )
        plt.axhline(0, color="black", linestyle="--")
        plt.xlabel("Flip step")
        plt.ylabel("Expected change in cut strain")
        plt.title("Expected cut strain change over 200 flips")
        plt.legend()
        plt.tight_layout()
        plt.show()


    Replay_undirected = False

if Replay_undirected == True:

    new_Graph, replay_cut_strain, replay_expected_changes = (
        replay_directed_history(
            "found_cut_multi_div8_200flips.json",
            samples=10000
        )
    )
    plt.figure(figsize=(10, 5))
    plt.plot(
                    range(len(replay_cut_strain)),
                    replay_cut_strain,
                    label="Actual strain"
                )
    plt.axhline(0, color="black", linestyle="--")
    plt.xlabel("Flip step")
    plt.ylabel("Actual cut strain - undirected")
    plt.title("Actual cut strain change over 200 flips")
    plt.legend()
    plt.tight_layout()
    plt.show()
    
    
    plt.figure(figsize=(10, 5))
    plt.plot(
                    range(len(replay_expected_changes)),
                    replay_expected_changes,
                    label="Estimated expected change"
                )
    plt.axhline(0, color="black", linestyle="--")
    plt.xlabel("Flip step")
    plt.ylabel("Expected change in cut strain - undirected")
    plt.title("Expected cut strain change over 200 flips")
    plt.legend()
    plt.tight_layout()
    plt.show()



show_in_and_out = False

if show_in_and_out == True:

    strain, contribution_S, contribution_T, interaction = (
        plot_expected_changes(
            "found_cut_multi_div8_200flips.json",
            step=50,
            repetitions=20,
            samples=10000
        )
    )
    

    convergance = True
    if convergance == True:
        Graph, S, T = create_ring_of_cliques(5, 16)
        results, all_strains, all_expected_changes = convergance_analysis(
                Graph, S, T,
                chains=30,
                rounds=5000,
                samples=2000,
                measurement_interval=50
            )


