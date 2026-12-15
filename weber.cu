//JMJ
//AMDG

// CUDA port of the OpenMP Weber / Newton N-body integrator.
//
// Build:  nvcc -O3 -arch=native weber.cu -o weber
//         (older nvcc: replace -arch=native with e.g. -arch=sm_80)
//
// Design notes
//  * The O(n^2) force loop is the GPU kernel: one thread per object "a",
//    looping over all sources "b" through shared-memory tiles.
//  * Double buffering (d_cur -> d_next) replaces the old "objectsOld" memcpy.
//  * Initial-condition generation stays on the host (serial) so that
//    srandom(999) is actually reproducible; the OpenMP version called
//    random() from several threads, which is a data race.
//  * Each step's state is copied back to the host to write the same
//    NNNNNN.txt / stats.txt files as before.

#include <stdio.h>
#include <unistd.h>		//for access()
#include <stdlib.h>		//for random()
#include <math.h>
#include <string.h>

#include <cuda_runtime.h>

#define BLOCK 128		//threads per block == tile size

#define CUDA_CHECK(call)                                                      \
    do {                                                                      \
	cudaError_t err_ = (call);                                            \
	if (err_ != cudaSuccess) {                                            \
	    fprintf(stderr, "CUDA error %s:%d: %s\n",                         \
		    __FILE__, __LINE__, cudaGetErrorString(err_));            \
	    exit(1);                                                          \
	}                                                                     \
    } while (0)

//random number in range [-1, 1] and [0, 1], respectively
#define rand11() (2.0*((double)random())/((double)(RAND_MAX))-1.0)
#define rand01() (((double)random())/((double)(RAND_MAX)))

typedef struct {
    double x, y, z;
} vec;

typedef struct {
    vec pos, vel, acc;
    //mass assumed = 1
    double T, U; //kinetic and potential energies
} obj;

/* ------------------------------------------------------------------ */
/* Host-side helpers                                                   */
/* ------------------------------------------------------------------ */

static inline double vecNorm(const vec *v) {
    return sqrt(v->x * v->x + v->y * v->y + v->z * v->z);
}

static inline double vecNormSqrd(const vec *v) {
    return v->x * v->x + v->y * v->y + v->z * v->z;
}

//Generate a vector in a random direction, of random length <= L
static vec randVec(double L)
{
    double x = L, y = L, z = L;
    while (sqrt(x * x + y * y + z * z) > L) {
	x = rand11() * L;
	y = rand11() * L;
	z = rand11() * L;
    }
    vec v = {x, y, z};
    return v;
}

//Generate a vector of length r in a random direction
static vec randUnitVec(double r)
{
    vec v = {rand11(), rand11(), rand11()};
    double norm = vecNorm(&v);
    v.x *= r / norm;
    v.y *= r / norm;
    v.z *= r / norm;
    return v;
}

//Generate a vector, of magnitude ∝ r from z-axis, in x-y plane tangent to point (x,y).
//Analogous to a flat rotation curve.
static vec tangentVec(double x, double y, double magnitude, double radius)
{
    vec v;
    v.z = 0;
    double theta = atan((y < 0 ? -y : y) / (x < 0 ? -x : x)),
	   r = sqrt(x * x + y * y);
    if (x > 0) {
	if (y > 0) { x = -cos(theta); y =  sin(theta); } //1st quad.
	else       { x =  cos(theta); y =  sin(theta); } //4th quad.
    } else {
	if (y > 0) { x = -cos(theta); y = -sin(theta); } //2nd quad.
	else       { x =  cos(theta); y = -sin(theta); } //3rd quad.
    }
    v.x = x * magnitude * r / radius;
    v.y = y * magnitude * r / radius;
    return v;
}

//numObjects objects randomly distributed in a solid sphere of radius rad,
//with rotational velocity ∥ to z axis.
static obj *generate_solid(int numObjects, double rad, double velMag)
{
    obj *objects = (obj *)calloc(numObjects, sizeof(obj));
    for (int i = 0; i < numObjects; i++) {
	objects[i].pos = randVec(rad);
	objects[i].vel = tangentVec(objects[i].pos.x, objects[i].pos.y, velMag, rad);
    }
    return objects;
}

//numObjects objects randomly distributed on a spherical shell of radius rad,
//with rotational velocity ∥ to z axis.
static obj *generate_shell(int numObjects, double rad, double velMag)
{
    obj *objects = (obj *)calloc(numObjects, sizeof(obj));
    for (int i = 0; i < numObjects; i++) {
	objects[i].pos = randUnitVec(rad);
	objects[i].vel = tangentVec(objects[i].pos.x, objects[i].pos.y, velMag, rad);
    }
    return objects;
}

/* ------------------------------------------------------------------ */
/* Output                                                              */
/* ------------------------------------------------------------------ */

static void printPhysicsStats(obj *objects, int numObjects, FILE *outFile, double t)
{
    double T = 0, U = 0; //total kinetic and potential energies
    for (int i = 0; i < numObjects; i++) {
	T += objects[i].T;
	U += objects[i].U;
    }
    fprintf(outFile, "% e % e % e\n", t, T, U);
}

static void printOut(obj *objects, int numObjects, FILE *outFile, double t)
{
    fprintf(outFile, "# t = %f\n", t);
    fprintf(outFile, "%6s "
		     "%13s %13s %13s %13s %13s %13s\n"
		     "#%5d "
		     "%13d %13d %13d %13d %13d %13d\n",
		     "#   ID",
		     "x", "y", "z", "dist", "T", "U",
		     1, 2, 3, 4, 5, 6, 7);
    for (int i = 0; i < numObjects; i++) {
	vec pos = objects[i].pos, vel = objects[i].vel;
	fprintf(outFile,
		"%6d "
		"% e % e % e % e "
		"% e % e\n",
		i, pos.x, pos.y, pos.z, vecNorm(&pos),
		0.5 * vecNormSqrd(&vel), objects[i].U);
    }
}

static void writeDataFile(obj *objects, int numObjects, int stepNumber, double t)
{
    FILE *f = NULL, *s = NULL; //frame (f) and stats (s) files
    char str[32];
    //Output "frame" file
    snprintf(str, sizeof str, "%06d.txt", stepNumber);
    if (!(f = fopen(str, "w")))
	goto error;
    printOut(objects, numObjects, f, t);
    //Append to stats file
    snprintf(str, sizeof str, "stats.txt");
    if (access(str, F_OK) == 0) { //stats.txt exists.
	if (!(s = fopen(str, "a")))
	    goto error;
    } else { //stats.txt doesn't exist; write header first
	if (!(s = fopen(str, "a")))
	    goto error;
	fprintf(s, "%13s %13s %13s\n"
		   "#%12d %13d %13d\n",
		   "#           t", "total T", "total U",
		   1, 2, 3);
    }
    printPhysicsStats(objects, numObjects, s, t);
    fclose(f);
    fclose(s);
    return;
error:
    fprintf(stderr, "Could not open file %s for writing\n"
	    "Perhaps there is no space left on the device.\n", str);
    if (f) fclose(f);
    exit(1);
}

/* ------------------------------------------------------------------ */
/* GPU kernel                                                          */
/* ------------------------------------------------------------------ */

//One thread per object. Reads every object's *old* state through shared-memory
//tiles, writes the updated state of object i into out[i].
//WEBER = true  -> Weber's force law
//WEBER = false -> Newton's force law
template <bool WEBER>
__global__ void integrateKernel(const obj *__restrict__ in, obj *__restrict__ out,
				int n, double dt)
{
    extern __shared__ obj tile[];   // BLOCK objects (11 doubles each: odd stride -> no bank conflicts)

    const int  i      = blockIdx.x * blockDim.x + threadIdx.x;
    const bool active = (i < n);

    obj a;
    if (active) a = in[i];

    //rezero acceleration and energies because they're only for current time step
    double ax = 0, ay = 0, az = 0, U = 0;

    for (int base = 0; base < n; base += blockDim.x) {
	//cooperatively load one tile of source objects
	int j = base + threadIdx.x;
	if (j < n) tile[threadIdx.x] = in[j];
	__syncthreads();

	if (active) {
	    int count = min((int)blockDim.x, n - base);
	    for (int k = 0; k < count; k++) {
		if (base + k == i) continue; //exclude self-interactions
		const obj *b = &tile[k];

		double dx = a.pos.x - b->pos.x;
		double dy = a.pos.y - b->pos.y;
		double dz = a.pos.z - b->pos.z;
		double r  = sqrt(dx * dx + dy * dy + dz * dz);
		double r3 = r * r * r;

		if (WEBER) {
		    //units: c = e = e' = 1
		    double dvx = a.vel.x - b->vel.x;
		    double dvy = a.vel.y - b->vel.y;
		    double dvz = a.vel.z - b->vel.z;
		    double dr_dt = (dx * dvx + dy * dvy + dz * dvz) / r;
		    double dr_dt_sqrd = dr_dt * dr_dt;
		    //NOTE: like the original, "a's acceleration" here is the running
		    //partial sum (ax, ay, az), while b's is the previous step's value.
		    double d2r_dt2 = (dvx * dvx + (-dx) * (b->acc.x - ax) +
				      dvy * dvy + (-dy) * (b->acc.y - ay) +
				      dvz * dvz + (-dz) * (b->acc.z - az)
				      - dr_dt_sqrd) / r;
		    //Weber's force law
		    double f = (1.0 - 0.5 * dr_dt_sqrd + r * d2r_dt2) / r3;
		    ax -= f * dx;   // (b - a) = -d
		    ay -= f * dy;
		    az -= f * dz;
		    U += (1.0 + dr_dt_sqrd) / r;
		} else {
		    //Newton's force law
		    ax -= dx / r3;
		    ay -= dy / r3;
		    az -= dz / r3;
		    U += 1.0 / r;
		}
	    }
	}
	__syncthreads(); //don't overwrite the tile while others still read it
    }

    if (active) {
	a.acc.x = ax; a.acc.y = ay; a.acc.z = az;
	a.U = U;
	//update position using current velocity and next time step's acceleration
	a.pos.x += 0.5 * ax * dt * dt + a.vel.x * dt;
	a.pos.y += 0.5 * ay * dt * dt + a.vel.y * dt;
	a.pos.z += 0.5 * az * dt * dt + a.vel.z * dt;
	//update velocity using next time step's acceleration
	a.vel.x += ax * dt;
	a.vel.y += ay * dt;
	a.vel.z += az * dt;
	//update kinetic energy
	a.T = 0.5 * (a.vel.x * a.vel.x + a.vel.y * a.vel.y + a.vel.z * a.vel.z);
	out[i] = a;
    }
}

/* ------------------------------------------------------------------ */
/* Simulation driver                                                   */
/* ------------------------------------------------------------------ */

static void simulate(double t_0, double t_f, double dt, obj *h_objects,
		     int numObjects, bool weber)
{
    double t = t_0;
    int totalSteps = (int)((t_f - t_0) / dt);
    size_t bytes = sizeof(obj) * (size_t)numObjects;

    obj *d_cur, *d_next;
    CUDA_CHECK(cudaMalloc(&d_cur,  bytes));
    CUDA_CHECK(cudaMalloc(&d_next, bytes));
    CUDA_CHECK(cudaMemcpy(d_cur, h_objects, bytes, cudaMemcpyHostToDevice));

    int grid  = (numObjects + BLOCK - 1) / BLOCK;
    size_t smem = BLOCK * sizeof(obj);

    //output initial condition:
    writeDataFile(h_objects, numObjects, 0, t);

    for (int step = 1; step <= totalSteps; step++) {
	if (weber)
	    integrateKernel<true ><<<grid, BLOCK, smem>>>(d_cur, d_next, numObjects, dt);
	else
	    integrateKernel<false><<<grid, BLOCK, smem>>>(d_cur, d_next, numObjects, dt);
	CUDA_CHECK(cudaGetLastError());

	//synchronous copy also waits for the kernel to finish
	CUDA_CHECK(cudaMemcpy(h_objects, d_next, bytes, cudaMemcpyDeviceToHost));
	writeDataFile(h_objects, numObjects, step, t += dt);

	obj *tmp = d_cur; d_cur = d_next; d_next = tmp; //swap buffers
    }

    CUDA_CHECK(cudaFree(d_cur));
    CUDA_CHECK(cudaFree(d_next));
}

/* ------------------------------------------------------------------ */
/* main                                                                */
/* ------------------------------------------------------------------ */

static void usage(void)
{
    printf("Usage:\n"
	   "\t-n: number of objects\n"
	   "\t-r: radius of \"Plummer\" sphere\n"
	   "\t-v: initial velocity for object on equator\n"
	   "\t\tThe initial velocity is in the x-y plane and ⟂ r.\n"
	   "\t\tIt is ∝ (dist. from z-axis)×(value given).\n"
	   "\t-i: initial time\n"
	   "\t-f: final time\n"
	   "\t-d: time step\n"
	   "Units are defined in terms of c = 1 and e = e' = 1.\n"
	   "Optional:\n\t-w: 0 = Newton's force (default: 1 = Weber's)\n"
	   "\t-s: 0 = solid spherical distribution, 1 = shell distribution (default: 1)\n"
	   "\t-h: this help message\n");
}

int main(int argc, char *argv[])
{
    int n = 0;                 //number of objects
    double radius = 0,         //radius of "Plummer" sphere
	   velMag = 0;         //magnitude of initial velocity for each object
    double t_0 = 0, t_f = 0, dt = 0;
    bool weber = true,         // false -> Newton's force law
	 shell = true;         // false -> solid spherical distribution (not shell)

    srandom(999); //fixed seed -> reproducible initial conditions

    for (int i = 1; i < argc; i++)
	if (strcmp(argv[i], "-h") == 0) { usage(); return 0; }

    if (!(argc >= 13 && argc <= 17)) {
	fprintf(stderr, "Wrong number of arguments\n");
	usage();
	return 1;
    }

    for (int i = 1; i < argc; i++) {
	if (argv[i][0] != '-') continue;
	if (i + 1 >= argc) {
	    fprintf(stderr, "Missing value after %s\n", argv[i]);
	    return 1;
	}
	switch (argv[i][1]) {
	case 'n':
	    n = atoi(argv[++i]);
	    if (n <= 0) { fprintf(stderr, "(n = %d) ≯ 0\n", n); return 1; }
	    break;
	case 'r':
	    radius = atof(argv[++i]);
	    if (radius <= 0) { fprintf(stderr, "(r = %f) ≯ 0\n", radius); return 1; }
	    break;
	case 'v':
	    velMag = atof(argv[++i]);
	    if (velMag < 0) { fprintf(stderr, "(v = %f) must be ≥ 0.\n", velMag); return 1; }
	    break;
	case 'i':
	    t_0 = atof(argv[++i]);
	    if (t_0 < 0) { fprintf(stderr, "(i = %f) must be ≥ 0.\n", t_0); return 1; }
	    break;
	case 'f':
	    t_f = atof(argv[++i]);
	    if (t_f <= 0) { fprintf(stderr, "(f = %f) ≯ 0\n", t_f); return 1; }
	    if (t_f <= t_0) { fprintf(stderr, "(f = %f) ≯ (i = %f)\n", t_f, t_0); return 1; }
	    break;
	case 'd':
	    dt = atof(argv[++i]);
	    if (dt <= 0) { fprintf(stderr, "(d = %f) ≯ 0\n", dt); return 1; }
	    break;
	case 'w': {
	    int w = atoi(argv[++i]);
	    if (!(w == 0 || w == 1)) { fprintf(stderr, "(w = %d) ≠ (0 or 1)\n", w); return 1; }
	    weber = (w == 1);
	    break;
	}
	case 's': {
	    int s = atoi(argv[++i]);
	    if (!(s == 0 || s == 1)) { fprintf(stderr, "(s = %d) ≠ (0 or 1)\n", s); return 1; }
	    shell = (s == 1);
	    break;
	}
	default:
	    fprintf(stderr, "Unknown option %s\n", argv[i]);
	    usage();
	    return 1;
	}
    }

    if (n <= 0 || radius <= 0 || t_f <= 0 || dt <= 0) {
	fprintf(stderr, "-n, -r, -f and -d are required.\n");
	usage();
	return 1;
    }

    int devCount = 0;
    CUDA_CHECK(cudaGetDeviceCount(&devCount));
    if (devCount == 0) { fprintf(stderr, "No CUDA device found.\n"); return 1; }
    cudaDeviceProp prop;
    CUDA_CHECK(cudaGetDeviceProperties(&prop, 0));

    printf("Generating random distribution of"
	   "\n\t%e objects each with"
	   "\n\tvelocity %e ∝ (dist. from z-axis)"
	   "\n\t%s of radius %e…\n",
	   (double)n, velMag, shell ? "on spherical shell" : "in sphere", radius);
    obj *objects = shell ? generate_shell(n, radius, velMag)
			 : generate_solid(n, radius, velMag);

    printf("Integrating %s's force law on GPU \"%s\"…"
	   "\n\tt = %e → %e\n\tΔt = %e\n",
	   weber ? "Weber" : "Newton", prop.name, t_0, t_f, dt);
    simulate(t_0, t_f, dt, objects, n, weber);

    printf("%e files written.\n", (double)((int)((t_f - t_0) / dt)));
    free(objects);
    return 0;
}
