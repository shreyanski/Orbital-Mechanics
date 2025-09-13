function [V1,V2] = HW5_LambertSolver(R1,R2,dT,mu,traj)
    
    global mu dT;   
    
    r1 = norm(R1);
    r2 = norm(R2);
    X12 = cross(R1,R2);
    if (strcmp(traj,"prograde"))
        if (X12(3) >= 0)
            dTheta = acos(dot(R1,R2)/(r1*r2));
        else
            dTheta = 2*pi - acos(dot(R1,R2)/(r1*r2));
        end
    else
        if (X12(3) >= 0)
            dTheta = 2*pi - acos(dot(R1,R2)/(r1*r2));
        else
            dTheta = acos(dot(R1,R2)/(r1*r2));
        end
    end
    A = sin(dTheta) * sqrt((r1*r2)/(1-cos(dTheta)));
    
    S  = @(z) HW5_stumpffS(z);
    C  = @(z) HW5_stumpffC(z);
    y  = @(z) r1 + r2 + A*(z*S(z)-1)/sqrt(C(z));
    F  = @(z) [y(z)/C(z)].^(3/2)*S(z) + A*sqrt(y(z)) - sqrt(mu)*dT;
    
    z = FindInitialZGuessForLambert(y,F);

    if (z==0)
        dF = sqrt(2)/40 * y(0)^(3/2) + A/8*sqrt(y(0)) + A*sqrt(1/(2*y(0)));
    else
        dF = @(z) [y(z)/C(z)]^(3/2)*[(1/2/z)*(C(z)-3*S(z)/2/C(z)) + 3*S(z)^2/4/C(z)] ...
            + (A/8)*[3*S(z)*sqrt(y(z))/C(z) + A*sqrt(C(z)/y(z))];
    end
    
    i = 0;
    newtonRatio = 1;
    while (abs(newtonRatio)>1e-9) && (i<=1000)
        i = i + 1;
        newtonRatio = (F(z)/dF(z));
        z = z - newtonRatio;
    end
    
    [f,g,fdot,gdot] = HW5_LagrangeCoeffZ( r1,r2,dTheta,z,mu );
    V1 = (1/g) * (R2 - f*R1);
    V2 = (1/g) * (gdot*R2 - R1);
    
end
   
        