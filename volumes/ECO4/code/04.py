"""ECO4, chapitre 4 : la vraisemblance normale quand les chocs ne sont pas normaux. NumPy seul, environ une minute.
   Depuis la racine du dépôt :  python volumes/ECO4/code/04.py"""
import csv, math
import numpy as np

class SAR:
    """Estimation d'un SAR par la vraisemblance normale. Y : une carte par colonne."""
    def __init__(s, W, X):
        s.W, s.X, s.n, s.k = W, X, len(W), X.shape[1]; s.I = np.eye(s.n); s.Q = np.linalg.qr(X)[0]; s.M = s.I - s.Q @ s.Q.T; s.om = np.linalg.eigvals(W).real; s.G = np.linspace(max(-.999, 1 / s.om.min() + .001), .999, 1500); s.ld = np.log(1 - s.G[:, None] * s.om).sum(1); s.cache, s.A2, s.ech, s.pas = {}, {}, {}, 7
    def A(s, r): return s.W @ np.linalg.inv(s.I - r * s.W)
    def rho(s, Y):
        V = s.W @ Y; a, b = s.M @ Y, s.M @ V; r = s.G[:, None]; L = s.ld[:, None] - s.n / 2 * np.log((a * a).sum(0) - 2 * r * (a * b).sum(0) + r * r * (b * b).sum(0)); i = np.clip(L.argmax(0), 1, len(s.G) - 2); c = np.arange(L.shape[1]); u, v, w = L[i - 1, c], L[i, c], L[i + 1, c]; return s.G[i] + (s.G[1] - s.G[0]) * (u - w) / (2 * (u - 2 * v + w))
    def morceaux(s, r):
        """Ce qui ne dépend que de la carte et de rho, arrondi (s.pas décimales) pour aller vite."""
        q = round(float(np.clip(r, -.98, .98)), s.pas)
        if q not in s.cache: A = s.A(q); s.A2[q], s.ech[q] = A, np.trace(A) / s.n; e = np.diag(A) - np.trace(A) / s.n; B = A - np.trace(A) / s.n * s.I; S = B + B.T; s.cache[q] = s.M @ A @ s.X, e, np.sum(B * B.T) + np.sum(B * B), np.tril(S, -1), B
        return s.cache[q]
    def marges(s, y, r):
        """Écarts-types de rho : formule normale, corrigée (kurtosis et asymétrie), sandwich naïf, sandwich par ordre d'arrivée."""
        MA, e, IC, T, B = s.morceaux(r); z = y - r * s.W @ y; b = np.linalg.lstsq(s.X, z, rcond=None)[0]; u = z - s.X @ b; s2 = u @ u / s.n; u = u / math.sqrt(s2); m = MA @ b / math.sqrt(s2); J = m @ m + IC; k3, k4 = (u ** 3).mean(), (u ** 4).mean() - 3
        naif = ((m * u + u * (B @ u) - np.diag(B)) ** 2).sum(); ordre = ((m * u + e * (u ** 2 - 1) + u * (T @ u)) ** 2).sum(); G = np.linalg.inv(s.X.T @ s.X); c = G @ (s.X.T @ (s.A2[round(float(np.clip(r, -.98, .98)), s.pas)] @ (s.X @ b))); return 1 / math.sqrt(J), math.sqrt(max(J + k4 * (e @ e) + 2 * k3 * (m @ e), .05 * J)) / J, math.sqrt(naif) / J, math.sqrt(ordre) / J, s2, k3, k4, b[-1], math.sqrt(s2 * G[-1, -1] + c[-1] ** 2 / J), s.ech[round(float(np.clip(r, -.98, .98)), s.pas)]

h = np.random.default_rng(404)
LOIS = {"normale": lambda q: h.normal(size=q), "Laplace": lambda q: h.laplace(size=q) / math.sqrt(2), "Student 5": lambda q: h.standard_t(5, size=q) / math.sqrt(5 / 3), "exponentielle": lambda q: h.exponential(size=q) - 1, "log-normale": lambda q: (h.lognormal(0, .75, size=q) - math.exp(.75 ** 2 / 2)) / math.sqrt((math.exp(.75 ** 2) - 1) * math.exp(.75 ** 2)), "deux valeurs": lambda q: h.choice([-1., 1.], size=q)}

D = "donnees/"
def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T = lire("algerie/wilayas_2008.csv"); code, nom = [q["code"] for q in T], [q["wilaya"] for q in T]; N = 48; pop, urb, ana = (np.array([float(q[k]) for q in T]) for k in ("population", "urbanisation", "analphabetisme")); C = np.zeros((N, N))
for q in lire("algerie/contiguite_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); X = np.column_stack([np.ones(N), urb / 10, ana / 10]); Z = SAR(W, X)
def par_code(l, k): d = {q["code"]: float(q[k]) for q in l}; return np.array([d[c] for c in code])
eau = np.zeros(N)
for q in lire("eau/credits_48.csv"): eau[code.index(q["code"])] += float(q["consommation_kda"])
Y = {"PME": par_code([q for q in lire("pme/pme_48.csv") if q["periode"] == "2022-12"], "pme"), "industrie": par_code(lire("pme/industrie_2014.csv"), "emploi"), "eau": eau}; Y = {k: np.log(1000 * v / pop) for k, v in Y.items()}

print("1. Trois communes en ligne et quatre villages autour d'un lac, rho = 0,5, sans variable (exemples inventés)"); PETIT = {}
for t, V in (("ligne", np.array([[0, 1, 0], [.5, 0, .5], [0, 1, 0]])), ("lac", np.array([[0, .5, 0, .5], [.5, 0, .5, 0], [0, .5, 0, .5], [.5, 0, .5, 0]])), ("ville et 3 communes", np.array([[0, 1 / 3, 1 / 3, 1 / 3], [1, 0, 0, 0], [1, 0, 0, 0], [1, 0, 0, 0]]))):
    A = V @ np.linalg.inv(np.eye(len(V)) - .5 * V); B = A - np.trace(A) / len(V) * np.eye(len(V)); d, IC = np.diag(B) @ np.diag(B), np.sum(B * B.T) + np.sum(B * B); PETIT[t] = np.diag(A), d, IC, math.sqrt(1 + 6 * d / IC); print(f"   {t:<20} échos {np.diag(A).round(3)} ; dispersion {d:.3f} ; information {IC:.3f} ; aplatissement 6 : marge de rho x {PETIT[t][3]:.3f}, marge de la variance x 2")

print("\n2. Trois études : les résidus sont-ils normaux ?"); ETU = {}
for q, y in Y.items():
    r = Z.rho(y[:, None])[0]; z = y - r * W @ y; b = np.linalg.lstsq(X, z, rcond=None)[0]; u = z - X @ b; u /= u.std(); m = Z.marges(y, r); jb = N / 6 * (m[5] ** 2 + m[6] ** 2 / 4); MA, e, IC, *_ = Z.morceaux(r); o = np.argsort(-abs(u)); ETU[q] = dict(r=r, b=b, u=u, m=m, jb=jb, disp=e @ e, J=1 / m[0] ** 2)
    print(f"   {q:<10} rho {r:.3f} ; asymétrie {m[5]:.2f}, aplatissement {m[6]:.2f}, Jarque-Bera {jb:.2f} ; écart-type normal {m[0]:.4f}, corrigé {m[1]:.4f}, naïf {m[2]:.4f}, par ordre {m[3]:.4f} ; information {1/m[0]**2:.1f}, dispersion des échos {e@e:.4f} ; extrêmes : " + ", ".join(f"{nom[i]} {u[i]:.1f}" for i in o[:3]))

def essai(Z, b, s2, r, lois, K):
    res = {}; Z.pas = 2
    for l in lois:
        E = LOIS[l]((Z.n, K)); y = np.linalg.solve(Z.I - r * Z.W, (Z.X @ b)[:, None] + math.sqrt(s2) * E); p = Z.rho(y); M = np.array([Z.marges(y[:, j], p[j]) for j in range(K)]); c = [100 * (abs(p - r) < 1.96 * M[:, j]).mean() for j in range(4)]; v = M[:, 4] * Z.n / (Z.n - Z.k); sv = [v * np.sqrt((2 + q) / Z.n + (2 * M[:, 9] * M[:, 0]) ** 2) for q in (0, M[:, 6])]; res[l] = dict(moy=p.mean(), sd=p.std(), cov=c, se=[np.median(M[:, j]) for j in range(4)], s2=v.mean() / s2, cs=[100 * (abs(v - s2) < 1.96 * q).mean() for q in sv], pente=100 * (abs(M[:, 7] - b[-1]) < 1.96 * M[:, 8]).mean())
        print(f"   {l:<14} rho {p.mean():.3f} (dispersion {p.std():.3f}) ; intervalles justes : normale {c[0]:.1f}, corrigée {c[1]:.1f}, naïf {c[2]:.1f}, par ordre {c[3]:.1f} ; variance {res[l]['s2']:.2f}, intervalles : normale {res[l]['cs'][0]:.1f}, corrigée {res[l]['cs'][1]:.1f} ; pente {res[l]['pente']:.1f}")
    return res
e = ETU["industrie"]; print("\n3. 48 wilayas, pentes et variance de l'industrie, rho = 0,5, 4 000 cartes"); S48 = essai(Z, e["b"], e["m"][4], .5, LOIS, 4000)
def damier(c):
    I = np.arange(c * c).reshape(c, c); Q = np.zeros((c * c, c * c))
    for a, b in ((I[:, 1:], I[:, :-1]), (I[1:], I[:-1])): Q[a.ravel(), b.ravel()] = Q[b.ravel(), a.ravel()] = 1
    return Q / Q.sum(1, keepdims=True)
print("\n4. Damier de 400 cases, beta = 1, sigma = 1"); U = SAR(damier(20), np.column_stack([np.ones(400), h.normal(size=400)])); S400 = essai(U, np.array([0, 1.]), 1., .5, LOIS, 2000); print("   dispersion des échos", round(float(U.morceaux(.5)[1] @ U.morceaux(.5)[1]), 3), "information de la carte", round(U.morceaux(.5)[2], 1))
print("\n5. 40 étoiles : une ville et 9 communes qui ne touchent qu'elle, sans variable"); et = np.zeros((10, 10)); et[0, 1:] = 1 / 9; et[1:, 0] = 1; ET = SAR(np.kron(np.eye(40), et), np.ones((400, 1))); SET = essai(ET, np.array([0.]), 1., .5, LOIS, 2000); q = ET.morceaux(.5); print("   dispersion des échos", round(float(q[1] @ q[1]), 2), "information de la carte", round(q[2], 1))

print("\n6. Des chocs sans variance : loi de Cauchy, damier de 400 cases, 2 000 cartes"); E = h.standard_cauchy(size=(400, 2000)); p = U.rho(np.linalg.solve(U.I - .5 * U.W, U.X[:, 1:] + E)); q = np.array([[m[0], m[7]] for m in (U.marges(np.linalg.solve(U.I - .5 * U.W, U.X[:, 1] + E[:, j]), p[j]) for j in range(2000))]); CAU = p.mean(), p.std(), 100 * (abs(p - .5) < 1.96 * q[:, 0]).mean(), *np.quantile(q[:, 1], [.025, .975]); print(f"   rho {CAU[0]:.3f} (dispersion {CAU[1]:.3f}) ; intervalles justes {CAU[2]:.1f} % ; pente (vraie valeur 1) : 95 % des estimations entre {CAU[3]:.1f} et {CAU[4]:.1f}")

Z.pas = 7; print("\n7. Une erreur de saisie : la valeur d'une seule wilaya multipliée par 10"); FRAG = {}
for q in ("industrie", "PME"): V = np.tile(Y[q][:, None], (1, N)); V[np.arange(N), np.arange(N)] += math.log(10); FRAG[q] = Z.rho(V); o = np.argsort(FRAG[q]); print(f"   {q:<10} rho au départ {ETU[q]['r']:.2f} ; " + ", ".join(f"{nom[i]} {FRAG[q][i]:.2f}" for i in (*o[:4], *o[-3:])), f"; médiane {np.median(FRAG[q]):.2f} ; sorties de l'intervalle à 95 % : {(abs(FRAG[q] - ETU[q]['r']) > 1.96 * ETU[q]['m'][0]).sum()}")
y = Y["industrie"].copy(); i = int(np.argmin(FRAG["industrie"])); y[i] += math.log(10); r = Z.rho(y[:, None])[0]; m = Z.marges(y, r); ERR = r, m; print(f"   {nom[i]} : rho {r:.2f}, écart-type {m[0]:.2f} ; aplatissement {m[6]:.1f}, Jarque-Bera {N / 6 * (m[5] ** 2 + m[6] ** 2 / 4):.1f}")
