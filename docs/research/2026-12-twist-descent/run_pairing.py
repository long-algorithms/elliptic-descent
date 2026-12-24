import sys, json
from pairing import observe, directions, reconstruct, distribution, P, perf_counter
from bench import A

V = {4: [7, 31, 359, 599], 6: [13, 181, 269, 421, 829, 941]}


def progress(*args):
    print(*args, flush=True)


if __name__ == "__main__":
    n = int(sys.argv[1])
    P.allocatemem(512000000)
    t = perf_counter()
    data = observe(A, V[n], directions(A, V[n], 30), progress)
    print("observed", perf_counter() - t, flush=True)
    cert = reconstruct(data, progress)
    print("fit", perf_counter() - t, flush=True)
    print(distribution(cert), perf_counter() - t)
    with open(f"ct{n}.json", "w") as f:
        json.dump(cert, f, indent=2)
