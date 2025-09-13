from matplotlib import pyplot as plt

Ta = 205
Pa = 11.6e3
Qr = 45000000             
eta_b = 0.98
total_T4 = 3000

mach=[1,2,3,4]
r = 287
gamma_c = 1.4
gamma_h = 1.3

cp_c = gamma_c * r / (gamma_c - 1)
cp_h  = gamma_h  * r / (gamma_h  - 1)

tsfc_arr = []
T_ma_arr = []
f_arr = []
m_arr = []

def ramjet_analysis(mach):

    total_Pa = Pa * ((1+(gamma_c-1)/2)*mach**2)**(gamma_c/(gamma_c-1))
    total_Ta = Ta * (1+((gamma_c-1)/2)*mach**2)

    total_P2 = total_Pa * (1-0.1*(mach-1)**(1.5))
    total_P3 = 0.8 * total_P2
    total_P4 = 0.95 * total_P3
    total_P6 = 0.99 * total_P4

    f = ((total_T4/total_Ta)-1)/(((eta_b*Qr)/(cp_h*total_Ta))-(total_T4/total_Ta))
    T_ma = (mach*((gamma_c*r*Ta)**0.5)) * ((1+f)*((total_T4/Ta)**0.5)*((1+((gamma_c-1)/2)*mach**(-0.5))-1))
    tsfc = f/T_ma

    m_arr.append(mach)
    tsfc_arr.append(tsfc*1000)
    f_arr.append(f)
    T_ma_arr.append(T_ma)
    

for val in mach:
    ramjet_analysis(val)


print('TSFC:')
print(tsfc_arr)
print()
print('T_ma:')
print(T_ma_arr)
print()
print('f:')
print(f_arr)

fig, axs = plt.subplots(2)
axs[0].plot(m_arr,tsfc_arr)
axs[1].plot(m_arr,T_ma_arr)
plt.show()
