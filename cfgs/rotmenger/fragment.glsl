// Mandelbox shader by Rrrola
// Original formula by Tglad
// - http://www.fractalforums.com/3d-fractal-generation/amazing-fractal
//bermarte:k-menger by knighty
#include "setup.inc"
#line 6

#define d de_menger

#define P0 p0                    // standard Mandelbox
//#define P0 vec4(par[1].x,par[1].y,par[2].y,1)  // Mandelbox Julia

#define SCALE par[0].y// {min=-3 max=3 step=.001}
#define MINRAD2 par[0].x// {min=0 max=3 step=.001}

#define CX par[6].x// {min=0 max=3 step=.001}
#define CY par[7].x// {min=0 max=3 step=.001}
#define CZ par[8].x// {min=0 max=3 step=.001}
#define Angle par[3].x// {min=-1 max=2 step=.001}
#define scale par[4].x// {min=0 max=9 step=.001}

#define DIST_MULTIPLIER 1.0
#define MAX_DIST 4.0

// Camera position and direction.
//varying vec3 eye, dir;

// Interactive parameters.
uniform vec3 par[10];

uniform float
  min_dist,           // Distance at which raymarching stops.
  ao_eps,             // Base distance at which ambient occlusion is estimated.
  ao_strength,        // Strength of ambient occlusion.
  glow_strength,      // How much glow is applied after max_steps.
  dist_to_color;      // How is background mixed with the surface color after max_steps.

//uniform float xres, yres, speed;

uniform int iters,    // Number of fractal iterations.
  color_iters,        // Number of fractal iterations for coloring.
  max_steps;          // Maximum raymarching steps.

// Colors. Can be negative or >1 for interestiong effects.
vec3 backgroundColor = vec3(0.07, 0.06, 0.16),
  surfaceColor1 = vec3(0.95, 0.64, 0.1),
  surfaceColor2 = vec3(0.89, 0.95, 0.75),
  surfaceColor3 = vec3(0.55, 0.06, 0.03),
  specularColor = vec3(1.0, 0.8, 0.4),
  glowColor = vec3(0.03, 0.4, 0.4),
  aoColor = vec3(0, 0, 0);

// precomputed constants
float minRad2 = clamp(MINRAD2, 1.0e-9, 1.0);
vec4 scale2 = vec4(SCALE, SCALE, SCALE, abs(SCALE)) / minRad2;
float absScalem1 = abs(SCALE - 1.0);
float AbsScaleRaisedTo1mIters = pow(abs(SCALE), float(1-iters));

// rotations
//float Angle = par[3].x;
float csat = cos(Angle);
float ssat = sin(Angle);
float usat = 1.0 - csat;
vec3 rotAxis = vec3(par[2].x, par[2].y, par[3].y);
vec3 z0 = (dot(rotAxis, rotAxis) > 1.0e-12) ? normalize(rotAxis) : vec3(0.0, 0.0, 1.0);
mat3 RotationMatrix = mat3( z0.x*z0.x*usat + csat,      z0.x*z0.y*usat + z0.z*ssat, z0.x*z0.z*usat - z0.y*ssat,
                            z0.y*z0.x*usat - z0.z*ssat, z0.y*z0.y*usat + csat,      z0.y*z0.z*usat + z0.x*ssat,
			    z0.z*z0.x*usat + z0.y*ssat, z0.z*z0.y*usat - z0.x*ssat, z0.z*z0.z*usat + csat
		      );
// Compute the distance from `pos` to the Mandelbox.
float de_box(vec3 pos) {
  vec4 p = vec4(pos,1), p0 = p;  // p.w is the distance estimate

  for (int i=0; i<iters; i++) {
    // box folding: if (p>1) p = 2-p; else if (p<-1) p = -2-p;
    //    p.xyz = abs(1.0+p.xyz) - p.xyz - abs(1.0-p.xyz);  // add;add;abs.add;abs.add (130.4%)
    //    p.xyz = clamp(p.xyz*0.5+0.5, 0.0, 1.0) * 4.0 - 2.0 - p.xyz;  // mad.sat;mad;add (102.3%)
    p.xyz = clamp(p.xyz, -1.0, 1.0) * 2.0 - p.xyz;  // min;max;mad

    // sphere folding: if (r2 < minRad2) p /= minRad2; else if (r2 < 1.0) p /= r2;
    float r2 = dot(p.xyz, p.xyz);
    p *= clamp(max(minRad2/r2, minRad2), 0.0, 1.0);  // dp3,div,max.sat,mul

    // scale, translate
    p = p*scale + P0;
  }
  return ((length(p.xyz) - absScalem1) / p.w - AbsScaleRaisedTo1mIters) * DIST_MULTIPLIER;
}

float de_menger(vec3 z0) {
    int i;
    //float scale=3.0;
    float r = 0.0;
    float halfZ = 0.5 * (scale - CZ);
    for (i = 0; i < iters; i++) {
        z0 = abs(z0);
        if (z0.x < z0.y) z0.xy = z0.yx;
        if (z0.x < z0.z) z0.xz = z0.zx;
        if (z0.y < z0.z) z0.yz = z0.zy;
        vec3 q = z0 - vec3(1.0);
        r = length(max(q, 0.0)) + min(q.x, 0.0);
        z0.x = z0.x * scale - CX * (scale - CX); // CX=CY=CZ was 1.0
        z0.y = z0.y * scale - CY * (scale - CY);
        z0.z = z0.z * scale;
        if (z0.z > halfZ) z0.z -= (scale - CZ);
        // Fold z continuously before rotating; without abs() here, the jump
        // from +halfZ to -halfZ gets mixed into x/y by RotationMatrix, creating
        // a discontinuous cut plane that causes raymarch overshooting.
        z0.z = abs(z0.z);
        z0.xyz *= RotationMatrix;
    }
    return r * pow(abs(scale), 1.0 - float(i)) * DIST_MULTIPLIER;
}

float de_for_host(vec3 p) { return d(p); }

// Compute the color at `pos`.
vec3 color(vec3 pos) {
  vec3 p = pos, p0 = p;
  float trap = 1.0;

  for (int i=0; i<color_iters; i++) {
    p.xyz = clamp(p.xyz, -1.0, 1.0) * 2.0 - p.xyz;
    float r2 = dot(p.xyz, p.xyz);
    p *= clamp(max(minRad2/r2, minRad2), 0.0, 1.0);
    p = p*scale2.xyz + P0.xyz;
    trap = min(trap, r2);
  }
  // c.x: log final distance (fractional iteration count)
  // c.y: spherical orbit trap at (0,0,0)
  vec2 c = clamp(vec2( 0.33*log(dot(p,p))-1.0, sqrt(trap) ), 0.0, 1.0);

  return mix(mix(surfaceColor1, surfaceColor2, c.y), surfaceColor3, c.x);
}


float normal_eps = 0.00001;

// Compute the normal at `pos`.
// `d_pos` is the previously computed distance at `pos` (for forward differences).
vec3 normal(vec3 pos, float d_pos, float side) {
  vec4 Eps = vec4(0, normal_eps, 2.0*normal_eps, 3.0*normal_eps);
  return normalize(vec3(
  // 2-tap forward differences, error = O(eps)
//    -d_pos+d(pos+Eps.yxx),
//    -d_pos+d(pos+Eps.xyx),
//    -d_pos+d(pos+Eps.xxy)

  // 3-tap central differences, error = O(eps^2)
    -side*d(pos-Eps.yxx)+side*d(pos+Eps.yxx),
    -side*d(pos-Eps.xyx)+side*d(pos+Eps.xyx),
    -side*d(pos-Eps.xxy)+side*d(pos+Eps.xxy)

  // 4-tap forward differences, error = O(eps^3)
//    -2.0*d(pos-Eps.yxx)-3.0*d_pos+6.0*d(pos+Eps.yxx)-d(pos+Eps.zxx),
//    -2.0*d(pos-Eps.xyx)-3.0*d_pos+6.0*d(pos+Eps.xyx)-d(pos+Eps.xzx),
//    -2.0*d(pos-Eps.xxy)-3.0*d_pos+6.0*d(pos+Eps.xxy)-d(pos+Eps.xxz)

  // 5-tap central differences, error = O(eps^4)
//    d(pos-Eps.zxx)-8.0*d(pos-Eps.yxx)+8.0*d(pos+Eps.yxx)-d(pos+Eps.zxx),
//    d(pos-Eps.xzx)-8.0*d(pos-Eps.xyx)+8.0*d(pos+Eps.xyx)-d(pos+Eps.xzx),
//    d(pos-Eps.xxz)-8.0*d(pos-Eps.xxy)+8.0*d(pos+Eps.xxy)-d(pos+Eps.xxz)
  ));
}


// Blinn-Phong shading model with rim lighting (diffuse light bleeding to the other side).
// `normal`, `view` and `light` should be normalized.
vec3 blinn_phong(vec3 normal, vec3 view, vec3 light, vec3 diffuseColor) {
  vec3 halfLV = normalize(light + view);
  float spe = pow(max( dot(normal, halfLV), 0.0 ), 32.0);
  float dif = dot(normal, light) * 0.5 + 0.75;
  return dif*diffuseColor + spe*specularColor;
}


// Ambient occlusion approximation.
float ambient_occlusion(vec3 p, vec3 n, float side) {
  float ao = 1.0, w = ao_strength/ao_eps;
  float dist = 2.0 * ao_eps;

  for (int i=0; i<5; i++) {
    float D = side * d(p + n*dist);
    ao -= (dist-D) * w;
    w *= 0.5;
    dist = dist*2.0 - ao_eps;  // 2,3,5,9,17
  }
  return clamp(ao, 0.0, 1.0);
}

void main() {
  vec3 eye_in, dp;
  if (!setup_ray(eye, dir, eye_in, dp)) return;

  vec3 p = eye_in;

#ifdef ST_CONE_PASS
  float D = d(p);
  float side = (D < 0.0) ? -1.0 : 1.0;
  float totalD = 0.0;
  float effSteps = 0.0;
  float cone_inv = 1.0 / (1.0 + cone_k);
  for (int steps = 0; steps < max_steps; steps++) {
    D = side * d(p + totalD * dp);
    // Account for min_dist hit radius so child rays never start past the
    // D < min_dist iso-surface on close silhouettes.
    float clearD = D - min_dist;
    float stepD = (clearD - totalD * cone_k) * cone_inv;
    if (clearD <= 0.0 || stepD <= clearD * 0.25) break;
    effSteps += stepD / max(D, 1.0e-9);
    totalD += stepD;
    if (totalD > MAX_DIST) break;
  }
  gl_FragColor = vec4(totalD, effSteps, side, 0.0);
#else
  float D;
  float side;
  float totalD;
  float coneSteps = 0.0;
  if (cone_k > 0.0) {
    vec3 coneData = texture2D(iCone, gl_FragCoord.xy / vec2(xres, yres)).xyz;
    totalD = coneData.x;
    coneSteps = coneData.y;
    side = (coneData.z < 0.0) ? -1.0 : 1.0;
    D = MAX_DIST;
  } else {
    D = d(p);
    side = (D < 0.0) ? -1.0 : 1.0;
    totalD = 0.0;
  }

  // Intersect the view ray with the rotated Menger using raymarching.
  int steps = 0;
  if (totalD < MAX_DIST) {
    for (; steps < max_steps; steps++) {
      D = side * d(p + totalD * dp);

      if (D < min_dist || totalD > MAX_DIST) break;

      totalD += D;
    }
  }

  p += totalD * dp;

  // Color the surface with Blinn-Phong shading, ambient occlusion and glow.
  vec3 col = backgroundColor;

  // We've got a hit or we're not sure.
  if (totalD < MAX_DIST) {
    vec3 n = normal(p, D, side);
    col = color(p);
    col = blinn_phong(n, -dp, normalize(eye_in+vec3(0,1,0)+dp), col);
    col = mix(aoColor, col, ambient_occlusion(p, n, side));

    // We've gone through all steps, but we haven't hit anything.
    // Mix in the background color.
    if (D > min_dist) {
      col = mix(col, backgroundColor, clamp(log(D/min_dist) * dist_to_color, 0.0, 1.0));
    }
  }

  // Glow is based on the number of steps.
  col = mix(col, glowColor,
            min(float(steps) + coneSteps, float(max_steps)) / float(max_steps) * glow_strength);

  write_pixel(dir, totalD, col);
#endif
}
