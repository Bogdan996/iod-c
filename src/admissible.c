#include "iod.h"
#include <math.h>
#include <string.h>
#include <stdint.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#define RE 6378.137
extern double vec3_dot(const vec3_t* a, const vec3_t* b);
extern double vec3_norm(const vec3_t* v);
extern void vec3_cross(const vec3_t* a, const vec3_t* b, vec3_t* out);
extern int kepler_universal(double dt, double r0, double vr0, double alpha, double mu, double* f, double* g, double* f_dot, double* g_dot);
void observation_jacobian_c(const vec3_t* r, const vec3_t* v, double dt, const vec3_t* sta_eci, double mu, double H[2][6]);

static void kepler_propagate_adm(const vec3_t* r0, const vec3_t* v0, double dt, double mu, vec3_t* r_out, vec3_t* v_out){
    double r0_norm=vec3_norm(r0); double v0_sq=vec3_dot(v0,v0); double vr0=vec3_dot(r0,v0)/r0_norm; double alpha=2/r0_norm - v0_sq/mu;
    double f,g,fd,gd; if(kepler_universal(dt,r0_norm,vr0,alpha,mu,&f,&g,&fd,&gd)!=0){ double rc=r0_norm*r0_norm*r0_norm; f=1-0.5*mu*dt*dt/rc; g=dt - mu*dt*dt*dt/(6*rc); fd=-mu*dt/rc; gd=f; }
    r_out->x=f*r0->x+g*v0->x; r_out->y=f*r0->y+g*v0->y; r_out->z=f*r0->z+g*v0->z;
    v_out->x=fd*r0->x+gd*v0->x; v_out->y=fd*r0->y+gd*v0->y; v_out->z=fd*r0->z+gd*v0->z;
}
static void compute_azel_adm(const vec3_t* r_sat, const vec3_t* sta, double* az, double* el){
    vec3_t dr={r_sat->x-sta->x,r_sat->y-sta->y,r_sat->z-sta->z}; double n=vec3_norm(&dr); vec3_t los={dr.x/n,dr.y/n,dr.z/n};
    double sn=vec3_norm(sta); vec3_t z={sta->x/sn,sta->y/sn,sta->z/sn}; vec3_t k={0,0,1}; vec3_t east; vec3_cross(&k,&z,&east);
    double en=vec3_norm(&east); if(en>1e-15){east.x/=en;east.y/=en;east.z/=en;} else {east.x=0;east.y=1;east.z=0;}
    vec3_t south; vec3_cross(&east,&z,&south);
    *az=atan2(vec3_dot(&los,&east), -vec3_dot(&los,&south)); *el=asin(vec3_dot(&los,&z));
}
static void azel_to_los_adm(double az,double el,const vec3_t* sta, vec3_t* los_eci){
    double ce=cos(el); double sez_x=-ce*cos(az), sez_y=ce*sin(az), sez_z=sin(el);
    double sn=vec3_norm(sta); vec3_t z={sta->x/sn,sta->y/sn,sta->z/sn}; vec3_t k={0,0,1}; vec3_t east; vec3_cross(&k,&z,&east);
    double en=vec3_norm(&east); if(en>1e-15){east.x/=en;east.y/=en;east.z/=en;} else {east.x=0;east.y=1;east.z=0;}
    vec3_t south; vec3_cross(&east,&z,&south);
    los_eci->x=sez_x*south.x+sez_y*east.x+sez_z*z.x;
    los_eci->y=sez_x*south.y+sez_y*east.y+sez_z*z.y;
    los_eci->z=sez_x*south.z+sez_y*east.z+sez_z*z.z;
    double n=vec3_norm(los_eci); los_eci->x/=n; los_eci->y/=n; los_eci->z/=n;
}
static uint64_t xorshift64(uint64_t* s){ uint64_t x=*s; x^=x<<13; x^=x>>7; x^=x<<17; *s=x; return x; }
static double rand_uni(uint64_t* seed, double a,double b){
    return a + (b-a)*(double)(xorshift64(seed) & 0xFFFFFF) / 16777216.0;
}

// analytic rho bounds
static int rho_bounds_analytic(const vec3_t* los, const vec3_t* sta, double* rho_min, double* rho_max){
    double sn=vec3_norm(sta); double LdotE=vec3_dot(los,sta);
    double a=1.0, b=2*LdotE, c=sn*sn - 4*RE*RE; // 2*RE as in Python (was 2*RE)^2
    double disc=b*b-4*a*c;
    if(disc<0) return -1;
    double s=sqrt(disc);
    double r1=(-b - s)/(2*a), r2=(-b + s)/(2*a);
    if(r2<0) return -1;
    *rho_min= fmax(0,r1); *rho_max=r2;
    if(*rho_max - *rho_min <1.0) return -1;
    return 0;
}

iod_status_t iod_admissible(const azel_t obs[], const vec3_t sta_eci[], int n_obs, double mu, orbit_state_t* result){
    if(n_obs<3) return IOD_ERR_TOO_FEW_OBS;
    if(n_obs>361) n_obs=361;
    int mid=n_obs/2;
    vec3_t los; azel_to_los_adm(obs[mid].azimuth, obs[mid].elevation, &sta_eci[mid], &los);
    double rho_min, rho_max;
    if(rho_bounds_analytic(&los, &sta_eci[mid], &rho_min,&rho_max)!=0) return IOD_ERR_NO_REAL_SOLUTION;
    // sample 1000, test 200 best
    const int N_SAMPLE=1000, N_TEST=200;
    double rhos[1000], rhodots[1000];
    uint64_t seed = 42 + (uint64_t)(fabs(obs[mid].azimuth)*1e6) + (uint64_t)(fabs(obs[mid].elevation)*1e6);
    if(seed==0) seed=12345;
    for(int i=0;i<N_SAMPLE;i++){
        double rho = rand_uni(&seed, rho_min, rho_max);
        double r = sqrt(rho*rho + 2*rho*vec3_dot(&los,&sta_eci[mid]) + vec3_dot(&sta_eci[mid],&sta_eci[mid]));
        double v_esc = sqrt(2*mu / fmax(r, RE));
        double rhodot = rand_uni(&seed, -v_esc, v_esc);
        rhos[i]=rho; rhodots[i]=rhodot;
    }
    vec3_t best_r={0,0,0}, best_v={0,0,0}; double best_res=1e99; int found=0;
    double ts_mid = obs[mid].timestamp;
    for(int i=0;i<N_TEST && i<N_SAMPLE; i++){
        double rho=rhos[i], rhodot=rhodots[i];
        vec3_t r = {sta_eci[mid].x + rho*los.x, sta_eci[mid].y + rho*los.y, sta_eci[mid].z + rho*los.z};
        vec3_t v = {rhodot*los.x, rhodot*los.y, rhodot*los.z};
        double res=0;
        for(int k=0;k<n_obs;k++){
            double dt=obs[k].timestamp - ts_mid;
            vec3_t rp,vp; kepler_propagate_adm(&r,&v,dt,mu,&rp,&vp);
            double azc,elc; compute_azel_adm(&rp,&sta_eci[k],&azc,&elc);
            double daz=obs[k].azimuth - azc; while(daz>M_PI) daz-=2*M_PI; while(daz<-M_PI) daz+=2*M_PI;
            double del=obs[k].elevation - elc;
            res+= daz*daz + del*del;
            if(res>best_res) break; // early exit
        }
        if(res<best_res){ best_res=res; best_r=r; best_v=v; found=1; }
    }
    if(!found) return IOD_ERR_NO_REAL_SOLUTION;
    // refine with BLS 20 iters (reuse batch_ls logic inline to avoid cross-file dep)
    double x[6]={best_r.x,best_r.y,best_r.z,best_v.x,best_v.y,best_v.z};
    double t_mid = ts_mid;
    double y[722]; double H[722][6];
    for(int it=0; it<12; it++){
        int rows=2*n_obs;
        for(int i=0;i<n_obs;i++){
            double dt=obs[i].timestamp - t_mid;
            vec3_t r0={x[0],x[1],x[2]}, v0={x[3],x[4],x[5]}, rp,vp;
            kepler_propagate_adm(&r0,&v0,dt,mu,&rp,&vp);
            double azc,elc; compute_azel_adm(&rp,&sta_eci[i],&azc,&elc);
            double daz=obs[i].azimuth-azc; while(daz>M_PI) daz-=2*M_PI; while(daz<-M_PI) daz+=2*M_PI;
            y[2*i]=daz; y[2*i+1]=obs[i].elevation - elc;
            double Hi[2][6]; observation_jacobian_c(&r0,&v0,dt,&sta_eci[i],mu,Hi);
            for(int k=0;k<6;k++){ H[2*i][k]=Hi[0][k]; H[2*i+1][k]=Hi[1][k]; }
        }
        double HtH[6][6]={0}, Hty[6]={0};
        for(int i=0;i<rows;i++) for(int j=0;j<6;j++) for(int k=0;k<6;k++) HtH[j][k]+=H[i][j]*H[i][k];
        for(int i=0;i<rows;i++) for(int j=0;j<6;j++) Hty[j]+=H[i][j]*y[i];
        for(int i=0;i<6;i++) HtH[i][i]+=1e-12;
        double inv[6][6]; if(mat6_inv((const double (*)[6])HtH, inv)!=0) break;
        double dx[6]={0}; for(int i=0;i<6;i++) for(int k=0;k<6;k++) dx[i]+=inv[i][k]*Hty[k];
        double dn=0,xn=0; for(int i=0;i<6;i++){dn+=dx[i]*dx[i]; xn+=x[i]*x[i];} dn=sqrt(dn); xn=sqrt(xn);
        for(int i=0;i<6;i++) x[i]+=dx[i];
        if(dn < 1e-6*xn + 1e-6) break;
        if(dn>1e4) return IOD_ERR_ITERATIONS;
    }
    vec3_t r_ref={x[0],x[1],x[2]}, v_ref={x[3],x[4],x[5]};
    double rn=vec3_norm(&r_ref); if(rn < RE) return IOD_ERR_NEGATIVE_RANGE;
    vec3_t h; vec3_cross(&r_ref,&v_ref,&h); double h2=vec3_dot(&h,&h); double v2=vec3_dot(&v_ref,&v_ref);
    double eps=v2/2 - mu/rn; double a = fabs(eps)>1e-12 ? -mu/(2*eps):1e10; if(a<=0) return IOD_ERR_NEGATIVE_SMA;
    double e=sqrt(fmax(0,1 - h2/(mu*a))); if(e<0||e>=1) return IOD_ERR_ECCENTRICITY;
    // if BLS gave insane, fallback to best_r
    if(!isfinite(r_ref.x)) { r_ref=best_r; v_ref=best_v; }
    result->position=r_ref; result->velocity=v_ref; result->epoch=t_mid;
    return IOD_SUCCESS;
}
