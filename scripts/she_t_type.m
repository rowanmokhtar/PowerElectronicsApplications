%% SHE_T_type.m
clear; clc;

Vdc = 800;                         
V1  = 400;                        
M   = V1 / ((4/pi) * (Vdc/2));    


F = @(a) [ cos(a(1)) - cos(a(2)) + cos(a(3)) - M;    
           cos(5*a(1)) - cos(5*a(2)) + cos(5*a(3));  
           cos(7*a(1)) - cos(7*a(2)) + cos(7*a(3)) ];

a0 = deg2rad([20 40 60]);          
a  = fsolve(F, a0);                

alpha_deg = rad2deg(a);          
alpha_rad = a;   

