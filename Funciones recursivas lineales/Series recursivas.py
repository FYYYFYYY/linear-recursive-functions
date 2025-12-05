import numpy as np
import matplotlib.pyplot as plt

""" Fn+1 = a0·Fn + a1·Fn-1 + a2·Fn-2 + . . . + am·Fn-m + K """

a = np.float64([3, -1, 5, 8, 21])  # [a0, a1, a2, . . . , am]

f_inicial = [1, 1, 4, 2, 5]  # [fm, fm-1, . . . , f1, f0]

def autovalores_degeneracion_alpha(a, f_inicial):
    a = list(np.flip(a))
    f_inicial = list(np.flip(f_inicial))

    raices = list(np.polynomial.polynomial.polyroots(a + [np.float64(-1)]))

    autovalores, degeneracion = [], []
    while len(raices) > 0:
        h = raices[0]
        if h in autovalores:
            raices.remove(h)
            continue

        autovalores.append(h)
        degeneracion.append(raices.count(h))

        raices.remove(h)

    m = len(a) - 1

    A = np.zeros((m + 1, m + 1), dtype=complex)

    for k in range(len(autovalores)):
        matriz = np.zeros((m + 1, degeneracion[k]), dtype=complex)
        matriz[0][0] = 1

        for i in range(1, m + 1):
            for j in range(degeneracion[k]):
                matriz[i][j] = np.power(i, j) * np.power(autovalores[k], i)

        l = sum(degeneracion[:k])

        for i in range(m + 1):
            for j in range(l, l + degeneracion[k]):
                A[i][j] = matriz[i][j - l]

    alpha = np.linalg.solve(A, f_inicial)

    return autovalores, degeneracion, alpha


def funcion_eval(n, autovalores, degeneracion, alpha):
    resultado = 0
    for k in range(len(autovalores)):
        l = sum(degeneracion[:k])
        suma = alpha[l]
        for i in range(1, degeneracion[k]):
            suma = suma + alpha[l+i]*(n**i)

        resultado = resultado + suma*(autovalores[k]**n)

    return resultado


datos = autovalores_degeneracion_alpha([1, 1], [1, 0])

y = []
for i in range(1001):
    y.append(int(funcion_eval(i, datos[0], datos[1], datos[2])))


y_2 = [0, 1]
for i in range(2,1001):
    y_2.append(y_2[i-1] + y_2[i-2])

x = [i for i in range(1001)]

plt.plot(x,y,".b")
plt.plot(x,y_2,".r")
plt.show()

print(y)
print(y_2)

a = 43466557686937456435688527675040625802564660517371780402481729089536555417949051890403879840079255169295922593080322634775209689623239873322471161642996440906533187938298969649928516003704476137795166849228875
b = 43466557686938914862637500386755014010958388901725051132915256476112292920052539720295234060457458057800732025086130975998716977051839168242483814062805283311821051327273518050882075662659534523370463746326528

print(a/b)

fn_s = ""

for k in range(len(autovalores)):
    if k != 0:
        fn_s = fn_s + " + "
    l = sum(degeneracion[:k])
    s = f"{autovalores[k]}^n * ({alpha[l]}"

    for i in range(1, degeneracion[k]):
        s = s + f" + {alpha[l+i]}*n**{i}"
    s = s + ")"

    fn_s = fn_s + s

print(fn_s)
print()






