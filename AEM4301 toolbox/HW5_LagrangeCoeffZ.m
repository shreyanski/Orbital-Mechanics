function [ f,g,fdot,gdot ] = HW5_LagrangeCoeffZ( r1,r2,dTheta,z,mu )
    
    A = sin(dTheta) * sqrt((r1*r2)/(1-cos(dTheta)));
    S  = @(z) stumpffS(z);
    C  = @(z) stumpffC(z);
    y  = @(z) r1 + r2 + A*(z*S(z)-1)/sqrt(C(z));

    
    f = 1 - y(z)/r1;
    g = A*sqrt(y(z)/mu);
    fdot = sqrt(mu)/r1/r2 * sqrt(y(z)/C(z)) * (z*S(z) - 1);
    gdot = 1 - y(z)/r2;

end




