import math
import numpy as np

def chi0(s):
    """Perfil suave chi_0(s) = 1 - S(4s - 5/2) de Leak_Bound_Twin_Primes_Lean4_v3.tex."""
    if s <= 0.625:
        return 1.0
    if s >= 0.875:
        return 0.0
    t = 4.0 * s - 2.5
    e1 = math.exp(-1.0 / t)
    e2 = math.exp(-1.0 / (1.0 - t))
    return 1.0 - e1 / (e1 + e2)


def sieve_mu_lam(N):
    spf = np.arange(N + 1, dtype=np.int32)
    for p in range(2, int(N ** 0.5) + 1):
        if spf[p] == p:
            spf[p * p : N + 1 : p] = np.minimum(spf[p * p : N + 1 : p], p)
    mu = np.zeros(N + 1, dtype=np.int8)
    mu[1] = 1
    lam = np.zeros(N + 1, dtype=np.float64)
    for n in range(2, N + 1):
        p = int(spf[n])
        m = n // p
        if m % p == 0:
            mu[n] = 0
        else:
            mu[n] = -mu[m]
        # von Mangoldt
        if spf[n] == n:
            lp = math.log(n)
            pk = n
            while pk <= N:
                lam[pk] = lp
                pk *= n
    return spf, mu, lam


def test_exact_square_identity():
    """
    Verifica a identidade ALGEBRICA EXATA (para TODO m >= 1, livre de quadrados ou nao!):
      |g_h(m)|^2 = sum_{k1, k2 < Y, lcm(k1,k2) | m} h(k1)*h(k2)*mu(u1)*mu(u2)*mu(t)^2 * 1_{(t, u1*u2)=1}
    onde g = gcd(k1, k2), u1 = k1/g, u2 = k2/g, t = m / lcm(k1, k2)!
    """
    print("=" * 96)
    print("CHECK 1: IDENTIDADE EXATA DE |g_h(m)|^2 PARA TODO m = 1..2000 (INCLUINDO NAO-LIVRES DE QUADRADOS!)")
    print("=" * 96)
    N = 2000
    Y = 30
    ell = math.log(Y)
    spf, mu, _ = sieve_mu_lam(N)
    h = np.array([0.0] + [math.log(k) * chi0(math.log(k) / ell) if k < Y else 0.0 for k in range(1, Y + 1)])

    max_err = 0.0
    for m in range(1, N + 1):
        # Lado esquerdo direto: g_h(m) = sum_{k | m, k < Y} h(k) * mu(m // k)
        gh = 0.0
        for k in range(1, min(m, Y - 1) + 1):
            if m % k == 0:
                gh += h[k] * int(mu[m // k])
        lhs = gh * gh

        # Lado direito pela formula exata em lcm(k1, k2) | m
        rhs = 0.0
        divs = [k for k in range(1, min(m, Y - 1) + 1) if m % k == 0]
        for k1 in divs:
            for k2 in divs:
                g = math.gcd(k1, k2)
                u1 = k1 // g
                u2 = k2 // g
                L = g * u1 * u2
                if m % L != 0:
                    continue
                t = m // L
                if math.gcd(t, u1 * u2) != 1:
                    continue
                if mu[t] == 0:
                    continue
                rhs += h[k1] * h[k2] * int(mu[u1]) * int(mu[u2])
        err = abs(lhs - rhs)
        if err > max_err:
            max_err = err
    assert max_err < 1e-12
    print(f"  [OK] Verificado para todos m = 1..{N} (Y = {Y}): erro maximo = {max_err:.2e}")


def test_graham_l2_scaling():
    """
    Verifica numericamente a lei de Graham-Selberg para o perfil suave chi_0 de Leak_Bound_Twin_Primes_Lean4_v3.tex:
      sum_{A < n <= 2A} Lambda(n) * |g_{h_N}(n+2)|^2  ~  C_{chi0} * A * log(Y)   (UMA unica potencia de log Y!)
    em contraste com a cota antiga sum Lambda(n) * H_m * tau_{<Y}(n+2) ~ A * (log Y)^2!
    """
    print("\n" + "=" * 96)
    print("CHECK 2: 2o MOMENTO DE GRAHAM-SELBERG sum_{A<n<=2A} Lambda(n)*|g_{h}(n+2)|^2  vs  A * log(Y)")
    print("=" * 96)
    A = 150000
    N = 2 * A + 10
    spf, mu, lam = sieve_mu_lam(N)

    # Calcula integral teorica da norma H^1 de u*chi_0(u): I = int_0^1 (d/du [u*chi_0(u)])^2 du
    us = np.linspace(0.0, 1.0, 20001)
    du = us[1] - us[0]
    F = np.array([u * chi0(u) for u in us])
    Fp = np.gradient(F, du)
    I_chi = float(np.sum(Fp ** 2) * du)
    print(f"  Constante de energia do perfil chi_0: int_0^1 (d/du [u*chi_0(u)])^2 du = {I_chi:.5f}")
    print("      Y    | log(Y) | sum Lam*|g_h|^2 / (A*log Y) | antigo sum Lam*Hm*tau<Y / (A*(log Y)^2) | ganho Cauchy-Schwarz")

    for Y in [20, 50, 120, 300, 800, 2000]:
        ell = math.log(Y)
        # Calcula g_h(m) para todo m in (A+2, 2A+2] via crivo por k < Y!
        gh = np.zeros(N + 1, dtype=np.float64)
        tau_Y = np.zeros(N + 1, dtype=np.float64)
        for k in range(1, Y):
            hk = math.log(k) * chi0(math.log(k) / ell)
            if hk != 0.0:
                # gh[k*d] += hk * mu[d]
                ds = np.arange(1, N // k + 1, dtype=np.int32)
                gh[k * ds] += hk * mu[ds]
                tau_Y[k * ds] += 1.0

        idx = np.arange(A + 1, 2 * A + 1)
        lam_slice = lam[idx]
        gh_slice = gh[idx + 2]
        tau_slice = tau_Y[idx + 2]

        s2 = float(np.sum(lam_slice * (gh_slice ** 2)))
        s1_old = float(np.sum(lam_slice * ell * tau_slice))
        s1_real = float(np.sum(lam_slice * np.abs(gh_slice)))
        # Ganho da nova cota (s2)^{1/2} * A^{1/2} sobre s1_old:
        ratio_s2 = s2 / (A * ell)
        ratio_old = s1_old / (A * ell * ell)
        cs_factor = s1_old / math.sqrt(s2 * A)
        print(f"    {Y:5d} | {ell:6.3f} |          {ratio_s2:8.4f}           |                 {ratio_old:8.4f}                  |     {cs_factor:6.2f}x menor")


if __name__ == "__main__":
    test_exact_square_identity()
    test_graham_l2_scaling()
