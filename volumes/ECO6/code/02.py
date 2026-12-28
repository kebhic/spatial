"""ECO6, chapitre 2 : la matrice V = (I - rho W)^-1, lue avec un promeneur. NumPy, quelques secondes.
   Depuis la racine du dépôt :  python volumes/ECO6/code/02.py"""
import csv, math
import numpy as np
D = "donnees/"; h = np.random.default_rng(602); np.set_printoptions(precision=3, suppress=True); inv = np.linalg.inv; bloc = lambda M: "\n   " + str(M).replace("\n", "\n   ")

print("1. Trois communes A - B - C, rho = 0,5 (exemple inventé)"); W3 = np.array([[0, 1, 0], [.5, 0, .5], [0, 1, 0]]); V3 = inv(np.eye(3) - .5 * W3)
print("   V, en sixièmes" + bloc(6 * V3) + "\n   où s'arrête le promeneur : (1 - rho) V, en douzièmes" + bloc(6 * V3) + f"\n   sommes des lignes {V3.sum(1)} ; des colonnes {V3.sum(0)}")

def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T0 = lire("algerie/wilayas_2008.csv"); code, nom = [q["code"] for q in T0], [q["wilaya"] for q in T0]; N = 48; pop, urb, ana = (np.array([float(q[k]) for q in T0]) for k in ("population", "urbanisation", "analphabetisme")); C = np.zeros((N, N))
for q in lire("algerie/contiguite_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); un = np.ones(N); X = np.column_stack([un, urb / 10, ana / 10])
def par_code(l, k): d = {q["code"]: float(q[k]) for q in l}; return np.array([d[c] for c in code])
eau = np.zeros(N)
for q in lire("eau/credits_48.csv"): eau[code.index(q["code"])] += float(q["consommation_kda"])
Y = {"PME": par_code([q for q in lire("pme/pme_48.csv") if q["periode"] == "2022-12"], "pme"), "industrie": par_code(lire("pme/industrie_2014.csv"), "emploi"), "eau": eau}; Y = {k: np.log(1000 * v / pop) for k, v in Y.items()}
I = np.eye(N); s = C.sum(1); om = np.linalg.eigvals(W).real
ordre = np.full((N, N), -1); ordre[I > 0] = 0; loin = I > 0
for k in range(1, N): neuf = (loin @ C > 0) & (ordre < 0); ordre[neuf] = k; loin = ordre >= 0
print(f"\n2. Le SAR de l'industrie, {N} wilayas"); y = Y["industrie"]; M = I - X @ np.linalg.pinv(X); u, v = M @ y, M @ W @ y; G = np.linspace(-.9, .97, 18701); L = np.log(1 - np.outer(G, om)).sum(1) - N / 2 * np.log(u @ u - 2 * G * (u @ v) + G ** 2 * (v @ v)); r = G[L.argmax()]; d = G[L > L.max() - 1.9207]; bas, haut = d[0], d[-1]; V = inv(I - r * W)
print(f"   rho estimé {r:.3f} ; intervalle à 95 % par le rapport de vraisemblance : de {bas:.2f} à {haut:.2f}\n   W : {100*np.mean(W == 0):.0f} % de zéros ; V : {np.sum(V < 1e-12)} zéro sur {N*N} ; plus petit élément {V.min():.1e} ({nom[np.unravel_index(V.argmin(), V.shape)[0]]} <- {nom[np.unravel_index(V.argmin(), V.shape)[1]]}) ; plus grand {V.max():.3f}")
print("   somme de chaque ligne, 1/(1 - rho) : " + " ; ".join(f"rho = {q:.2f} : {1/(1-q):.2f}, diagonale moyenne {np.trace(inv(I-q*W))/N:.2f}" for q in (bas, r, haut)))

print("\n3. Qui envoie le plus ? Somme de chaque colonne de V"); col = V.sum(0); o = np.argsort(-col)
print("   en tête : " + ", ".join(f"{nom[i]} {col[i]:.2f} ({s[i]:.0f} voisines)" for i in o[:6]) + "\n   en queue : " + ", ".join(f"{nom[i]} {col[i]:.2f} ({s[i]:.0f})" for i in o[-5:]) + f"\n   moyenne {col.mean():.2f} ; corrélation avec le nombre de voisines {np.corrcoef(col, s)[0, 1]:.2f} ; écart entre s_i V_ij et s_j V_ji : {np.abs(s[:, None]*V - (s[:, None]*V).T).max():.1e}")
a, b = nom.index("Djelfa"), nom.index("Laghouat"); a2 = max(((V[i, j] / V[j, i], i, j) for i in range(N) for j in range(N) if C[i, j])); print(f"   couple voisin le plus inégal : V({nom[a2[1]]}, {nom[a2[2]]}) = {V[a2[1], a2[2]]:.3f} contre {V[a2[2], a2[1]]:.3f}, rapport {a2[0]:.2f} = {s[a2[2]]:.0f}/{s[a2[1]]:.0f}")

print("\n4. Tours et distances : où va l'effet total ?"); T = {}
for q in (.3, r, .8):
    Vq = inv(I - q * W); tours = [(1 - q) * q ** k for k in range(7)]; dist = [(1 - q) * Vq[ordre == k].sum() / N for k in range(7)]; T[q] = tours, dist; m95 = next(m for m in range(400) if q ** (m + 1) <= .05); T[q, "m"] = m95
    print(f"   rho = {q:.2f} : part par nombre de tours " + " ".join(f"{100*z:.0f}" for z in tours) + " % ; par distance (0 = chez soi) " + " ".join(f"{100*z:.0f}" for z in dist) + f" % ; tours pour 95 % du total : {m95}")
print("   erreur si l'on s'arrête après m tours, rho estimé : " + ", ".join(f"m = {m} : {100*r**(m+1):.1f} %" for m in range(9)) + f" ; plus grande distance entre deux wilayas : {ordre.max()}")

print("\n5. Cent mille promeneurs partent de Djelfa"); K = 100000; pos = np.full(K, a); vit = np.ones(K, bool); CU = W.cumsum(1); PAS = np.zeros(K, int)
while vit.any(): vit &= h.random(K) < r; q = np.flatnonzero(vit); pos[q] = np.minimum((h.random(len(q))[:, None] > CU[pos[q]]).sum(1), N - 1); PAS[q] += 1
fin = np.bincount(pos, minlength=N) / K; th = (1 - r) * V[a]; o5 = np.argsort(-th)[:6]; print("   " + ", ".join(f"{nom[i]} {100*fin[i]:.1f} % (exact {100*th[i]:.1f})" for i in o5) + f" ; plus grand écart {100*np.abs(fin-th).max():.2f} point ; nombre moyen de pas {PAS.mean():.2f} (exact {r/(1-r):.2f})")
F = V / np.diag(V); print(f"   la diagonale est le maximum de chaque colonne : {bool((V.argmax(0) == np.arange(N)).all())} ; chance de passer un jour par Laghouat en partant de Djelfa {F[a, b]:.2f}, par Djelfa en partant de Laghouat {F[b, a]:.2f}")
print(f"   retour : la diagonale va de {np.diag(V).min():.3f} ({nom[np.diag(V).argmin()]}) à {np.diag(V).max():.3f} ({nom[np.diag(V).argmax()]})")

print("\n6. L'inverse existe, mais le film ne finit pas : deux communes"); W2 = np.array([[0, 1], [1, 0.]]); P2 = {}
for q in (.5, -.5, 1.5): P2[q] = inv(np.eye(2) - q * W2); print(f"   rho = {q} : V =" + bloc(P2[q]) + "\n      chez soi, après 0, 2, 4, 6 et 8 tours : " + ", ".join(f"{sum(q**k*np.linalg.matrix_power(W2, k)[0, 0] for k in range(m+1)):.2f}" for m in range(0, 9, 2)))

print("\n7. Sans inverser : une grille de 200 x 200 communes"); g = 200
def moy(z): t = np.zeros_like(z); c = np.zeros_like(z); t[1:] += z[:-1]; t[:-1] += z[1:]; t[:, 1:] += z[:, :-1]; t[:, :-1] += z[:, 1:]; c[1:] += 1; c[:-1] += 1; c[:, 1:] += 1; c[:, :-1] += 1; return t / c
e = np.zeros((g, g)); e[100, 100] = 1; z = e.copy(); m = 0
while True:
    zn = e + r * moy(z); m += 1; fini = np.abs(zn - z).max() < 1e-10; z = zn
    if fini: break
GRI = z; print(f"   V aurait {g**4:_} nombres, soit {8*g**4/1e9:.1f} Go. Une colonne demande {m} tours : chez soi {z[100, 100]:.3f}, voisine {z[100, 101]:.3f}, somme {z.sum():.3f}".replace("_", " "))
