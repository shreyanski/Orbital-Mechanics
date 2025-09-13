%%
% 4. Write a Matlab function to compute the time elapsed (t) since periapsis crossing given 
% the mean orbit rate (n), and the eccentricity (e), and the true anomaly (TA).
%
%    (a) n = 0.001 , e = 0.01 , TA = pi/2 rad
%    (b) n = 0.0001, e = 0.3  , TA = pi rad

part4a = computeDeltaTfromNETA(0.001,0.01,pi/2);
part4b = computeDeltaTfromNETA(0.00001,0.3,pi);
disp(table(part4a,part4b));


%%
% 5. Write a Matlab function to compute the true anomaly (?) given: the mean orbit rate (n),
% the eccentricity (e), and the time elapsed (t) since periapsis crossing. (Note: you can use 
% the kepler E.m function from the companion website to solve for E given e and mean anomaly M. 
% Or you can write your own function if you’d prefer.)

%    (a) n = 0.001, e = 0.01, t = 1,000 sec
%    (b) n = 0.00001, e = 0.3, t = 12,000 sec

part5a = computeTAfromTEN(0.001,0.01,1000);
part5b = computeTAfromTEN(0.00001,0.3,12000);
disp(table(part5a,part5b));
