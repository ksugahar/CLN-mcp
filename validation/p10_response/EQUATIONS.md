# Scalar ladder response

Inputs are ordered positive resistances and storage elements,
complex physical frequency s, and the real RL expansion point s0. The output
is the complex driving-point impedance in the same units as the resistances.
Set q = s - s0 for RL and use physical s for RC.

For RL, starting at the far end, combine each series resistance with the parallel
connection of its storage impedance and the remaining ladder. The storage
impedance is q L. A resistor termination is an
unpaired final series resistance. A storage termination is a final resistance
in series with the final storage impedance.

For storage impedance a, the one-stage storage-terminated result is R0 + a.
For two stages with impedances a and b, nodal elimination gives
R0 + a (R1 + b)/(a + R1 + b). For a resistor termination, set b = 0
in the two-resistor expression.

For RC, every R is a conductance branch to ground. Between successive
resistor nodes there is a series capacitor. Capacitance termination adds a
capacitor from the last node to ground. Resistance termination leaves the
last node with only its resistor to ground. Write a = 1/(s C0), b = 1/(s C1).
The single-node capacitor-terminated impedance is R0 a/(R0+a).
For two nodes the impedance is R0(a+T)/(R0+a+T), where T is R1 for
resistance termination and R1 b/(R1+b) for capacitance termination.
