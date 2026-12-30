import argparse
import os
import random


def write_graph(path, edges):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    # Sort by timestamp
    edges.sort(key=lambda x: (x[2], x[0], x[1]))
    with open(path, "w", encoding="utf-8") as f:
        for u, v, t in edges:
            if u != v:
                f.write(f"{u} {v} {t}\n")


def gen_er_temporal(rng, n=80, num_edges=900, t_max=40):
    edges = []
    for _ in range(num_edges):
        u = rng.randrange(n)
        v = rng.randrange(n)
        if u == v:
            continue
        if u > v:
            u, v = v, u
        t = rng.randint(1, t_max)
        edges.append((u, v, t))
    return edges


def gen_ba_temporal(rng, n=120, m_attach=3, t_max=50, repeat_factor=3):
    # Static BA backbone + temporal bursty edge occurrences
    targets = list(range(m_attach + 1))
    backbone = []
    for i in range(m_attach + 1):
        for j in range(i + 1, m_attach + 1):
            backbone.append((i, j))
    pool = []
    for u, v in backbone:
        pool.extend([u, v])
    for new_node in range(m_attach + 1, n):
        chosen = set()
        while len(chosen) < m_attach:
            chosen.add(rng.choice(pool))
        for t_node in chosen:
            u, v = min(new_node, t_node), max(new_node, t_node)
            backbone.append((u, v))
            pool.extend([u, v])

    edges = []
    for u, v in backbone:
        # Assign 1..repeat_factor timestamps, with slight temporal clustering
        base_t = rng.randint(1, t_max)
        cnt = rng.randint(1, repeat_factor)
        for _ in range(cnt):
            t = max(1, min(t_max, base_t + rng.randint(-5, 5)))
            edges.append((u, v, t))
    return edges


def gen_d_regular_temporal(rng, n=60, d=6, t_max=30, snapshots=6):
    # Approximate d-regular overlay over multiple active windows
    edges = []
    for s in range(snapshots):
        t_start = 1 + (s * t_max) // snapshots
        t_end = ((s + 1) * t_max) // snapshots
        stubs = []
        for u in range(n):
            stubs.extend([u] * max(1, d // 2))
        rng.shuffle(stubs)
        for i in range(0, len(stubs) - 1, 2):
            u, v = stubs[i], stubs[i + 1]
            if u != v:
                edges.append((min(u, v), max(u, v), rng.randint(t_start, max(t_start, t_end))))
    return edges


def gen_planted_burst(rng, n=100, t_max=45):
    edges = []
    # Sparse random background across [1, t_max]
    for _ in range(350):
        u = rng.randrange(n)
        v = rng.randrange(n)
        if u != v:
            edges.append((min(u, v), max(u, v), rng.randint(1, t_max)))
    # Planted dense community A (nodes 0..13) active in [8, 20]
    for i in range(14):
        for j in range(i + 1, 14):
            if rng.random() < 0.75:
                edges.append((i, j, rng.randint(8, 20)))
                if rng.random() < 0.4:
                    edges.append((i, j, rng.randint(8, 20)))
    # Planted dense community B (nodes 20..35) active in [22, 38]
    for i in range(20, 36):
        for j in range(i + 1, 36):
            if rng.random() < 0.65:
                edges.append((i, j, rng.randint(22, 38)))
    return edges


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out-dir", default=".")
    args = parser.parse_args()
    rng = random.Random(42)

    datasets = {
        "er_temporal.txt": gen_er_temporal(rng, n=80, num_edges=900, t_max=40),
        "ba_scale_free.txt": gen_ba_temporal(rng, n=120, m_attach=3, t_max=50, repeat_factor=3),
        "d_regular.txt": gen_d_regular_temporal(rng, n=60, d=6, t_max=30, snapshots=6),
        "planted_burst.txt": gen_planted_burst(rng, n=100, t_max=45),
        "large_ba.txt": gen_ba_temporal(rng, n=500, m_attach=4, t_max=80, repeat_factor=4),
    }

    for name, edges in datasets.items():
        p = os.path.join(args.out_dir, name)
        write_graph(p, edges)
        print(f"Generated {name}: {len(edges)} temporal edges -> {p}")


if __name__ == "__main__":
    main()
