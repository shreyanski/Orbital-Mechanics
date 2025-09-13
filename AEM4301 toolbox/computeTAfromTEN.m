function [TA] = computeTAfromTEN( n,e,time )
    
    % calculates the appropriate intermediaries for the specific type of
    % Kelperian orbit to compute the true anomaly after a given time
    % elapsed since periapsis crossing, mean anomaly and mean orbit rate.
    % 
    % Two intermediate functions are used to find the
    % eccentric and hyperbolic anomalies, both of them applying the Newton-Raphson
    % method when solving the elliptical and hyperbolic Kepler equations
    % for E and F, respectively.
    % elliptical Kepler eq: Me = E - e*sin(E)
    % hyperbolic Kepler eq: Mh = e*sinh(F) - F
    % 
    % inputs: mean orbit rate(n) , eccentricity(e) , time elapsed since
    %         periapsis crossing [sec]
    % intermediaries: eccentric anomaly(E) , elliptical mean anomaly(Me)
    %                 parabolic mean anomaly(Mp)
    %                 hyperbolic anomaly(F) , hyperbolic mean anomaly(Mh)
    % ouputs: true anomaly(TA) after the given elapsed time, in units of
    %         radians.
    %
    
    if (e < 0)
        
        error("The eccentricity value should be positive.");
   
    elseif (e == 0)
        
        TA = n * time;
        
    elseif (e < 1)
        
        Me  =  n * time;
        E   =  EccAnomFromMeanAnom(Me,e);
        TA  =  2 * atan( sqrt((1-e)/(1+e)) * tan(E/2) );
        
    elseif (e == 1)
        
        Mp   =  n * time;
        func =  @(TA) (1/2) * tan(TA/2) + (1/6) * (tan(TA/2))^3 - Mp;
        TA   =  fzero(func,0);
        
    else
        
        Mh   =  n * time;
        F    =  HypEccAnomFromMeanAnom(Mh,e);
        TA   =  2 * atan( tanh(F/2) * ((e+1)/(e-1))^(-1/2) );
        
    end
end