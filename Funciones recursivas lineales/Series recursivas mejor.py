import numpy as np
import matplotlib.pyplot as plt
import math

""" Fn+1 = a0·Fn + a1·Fn-1 + a2·Fn-2 + . . . + am·Fn-m + K """

a = np.float64([1, 1])  # [a0, a1, a2, . . . , am]

f_inicial = [1, 1]  # [fm, fm-1, . . . , f1, f0]

a = list(np.flip(a))

raices = list(np.polynomial.polynomial.polyroots(a + [np.float64(-1)]))

autovalores, degeneracion = [], []
while len(raices) > 0:
    h = raices[0]
    c = 0
    while h in raices:
        raices.remove(h)
        c = c + 1

    autovalores.append(h)
    degeneracion.append(c)


def w(i, k, j, autovalores):
    if k > j:
        return 0
    else:
        return math.pow(autovalores[i], j - k) * math.factorial(j) / math.factorial(j - k)

r = len(autovalores)
m = len(a) - 1

matriz = np.zeros((m + 1, m + 1), dtype=complex)
c = 0
for i in range(r):
    for k in range(degeneracion[i]):
        for j in range(m + 1):
            matriz[m-j][c] = w(i, k, j, autovalores)
        
        c = c + 1

coeficientes = np.linalg.solve(matriz, f_inicial)


def eval_serie(x,autovalores,degeneracion,coeficientes):
    r = len(autovalores)
    c = 0
    s1 = 0
    for i in range(r):
        s2 = 0
        for k in range(degeneracion[i]):
            p = 1
            for j in range(k):
                p = p * (x - j)
            
            if autovalores[i] < 0:
                s2 = s2 + coeficientes[c] * np.power(abs(autovalores[i]), (x - k)) * (np.cos(np.pi*x) + 1j*np.sin(np.pi*x)) * p
            
            else:
                s2 = s2 + coeficientes[c] * np.power(autovalores[i], (x - k)) * p

            c = c + 1
        
        s1 = s1 + s2
    
    return s1


serie_fibbo = [1,1]
for i in range(2, 400):
    n = serie_fibbo[i-1] + serie_fibbo[i-2]
    serie_fibbo.append(n)
    print(n, (n - eval_serie(i,autovalores,degeneracion,coeficientes))/n)
