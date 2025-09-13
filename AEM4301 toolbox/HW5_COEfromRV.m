function [ RA, w, i, a, e, h, theta ] = HW5_COEfromRV( R, V, mu )
    
    r = norm(R);
    v = norm(V);
    vR = dot(R,V)/r;
    H = cross(R,V);
    h = norm(H);
    unitK = [0 0 1];
    i = acos(dot(unitK,H)/h);
    
    N = cross(unitK,H);
    n = norm(N);
    unitI = [1 0 0];
    if (N(2)>=0)
        RA = acos(dot(unitI,N)/n);
    else
        RA = 2*pi - acos(dot(unitI,N)/n);
    end
    
    E = cross(V,H)/mu - R/r;
    e = norm(E);                                  
    
    if (E(3)>=0)
        w = acos(dot(N,E)/n/e);
    else
        w = 2*pi - acos(dot(N,E)/n/e);
    end
    
    if (vR>=0)
        theta = acos(dot(E,R)/e/r);
    else 
        theta = 2*pi - acos(dot(E,R)/e/r);
    end
    
    a = h^2/mu/(1-e^2);

end
    
    