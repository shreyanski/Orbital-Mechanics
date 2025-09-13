function [time] = computeDeltaTfromNETA( n,e,TA )
    
    % calculates the appropriate intermediaries for the specific type of
    % Kelperian orbit to compute the time elapsed since periapsis crossing
    % using the relation between mean anomaly and mean orbit rate.
    %
    % inputs: mean orbit rate(n) , eccentricity(e) , true anomaly(TA)
    % intermediaries: eccentric anomaly(E) , elliptical mean anomaly(Me)
    %                 parabolic mean anomaly(Mp)
    %                 hyperbolic anomaly(F) , hyperbolic mean anomaly(Mh)
    % ouputs: time elapsed since periapsis crossing, in units of seconds
    %
    if (e < 0)
        
        error("The eccentricity value should be positive.");
    
    elseif (e == 0)
        
        time =  TA / n;
        
    elseif (e < 1)
        
        E    =  2 * atan( sqrt((1-e)/(1+e)) * tan(TA/2) );
        Me   =  E - e*sin(E);
        time =  Me / n;
        
    elseif (e == 1)
        
        Mp   =  (1/2) * tan(TA/2) + (1/6) * (tan(TA/2))^3;
        time =  Mp / n;
        
    else
        
         F    =  2 * atanh( tan(TA/2) * ((e+1)/(e-1))^(-1/2) );
         Mh   =  e*sinh(F) - F;
         time =  Mh / n;
         
    end
    
end
        
        
        