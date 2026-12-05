function T = random_target()
R = 15 + (115 - 15) * rand();
V = -15 + (15 - (-15)) * rand();
Ang = -45 + (45 - (-45)) * rand();
T = [R, V, Ang];
end