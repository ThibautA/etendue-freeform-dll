/*
 * etendue_freeform - user defined surface for OpticStudio (sequential mode).
 *
 * Shape:  z(x, y)   = conic base (radius, conic) + sum a_ij x^i y^j        (lens units)
 * Phase:  phi(x, y) = sum b_ij x^i y^j                                     (radians)
 *
 * The phase is the same at every wavelength. It adds phi * wavelength / (2 pi) to the optical
 * path and phi's gradient to the tangential momentum of the ray, in refraction and in reflection.
 *
 * Parameters
 *   1        layout of the table (1)
 *   2 - 5    shape: step of the powers of x (0: no term), highest power of x, highest power of y,
 *            highest total degree
 *   6 - 9    phase: same four numbers
 *   10       number of coefficients, shape then phase
 *   13 ...   the coefficients: i = 0, step, 2 step ... ; j = 0, 1, 2 ... ; 1 <= i + j <= degree
 *   13 + n   end mark (1201). A table that was cut short has no end mark: rays then stop on the
 *            surface instead of crossing a plain conic.
 *
 * The two structures below follow the binary interface "UserDefinedSurface5" of OpticStudio.
 *
 * Build (64 bit): zig cc -target x86_64-windows-gnu -shared -O2 -s -o etendue_freeform.dll etendue_freeform.c
 *             or: cl /O2 /LD etendue_freeform.c
 */
#include <math.h>
#include <string.h>

#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#define CALL __stdcall
#else
#define EXPORT __attribute__((visibility("default")))
#define CALL
#endif

typedef struct {
    double x, y, z;                      /* point */
    double l, m, n;                      /* direction cosines */
    double ln, mn, nn;                   /* surface normal */
    double path;                         /* path change; scale factor for type 10 */
    double sag1, sag2;
    double index, dndx, dndy, dndz;
    double rel_surf_tran;
    double udreserved1, udreserved2, udreserved3, udreserved4;
    char string[20];
} USER_DATA;

typedef struct {
    int type, numb;
    int surf, wave;
    int unit, serial;
    int is_a_mirror, is_in_mirror_space, is_air;
    int ireserved[100];
    int did_polar;
    int max_parameter, max_extradata;
    double Exr, Exi, Eyr, Eyi, Ezr, Ezi, Ewr, Ewi;
    double dbreserved[100];
    double wavelength, pwavelength;      /* micrometres */
    double n1, n2;
    double cv, thic, sdia, k;
    double param[256];
    char glass[200];
    char comment[200];
    int datasurf_numvalues;
    double datasurf_values[4801];
} FIXED_DATA5;

#ifdef SOURCE_SHA                        /* fingerprint of this file, set by the build */
EXPORT const char etendue_source[] = SOURCE_SHA;
#endif

#define LAYOUT 1
#define END_MARK 1201.0
#define FIRST 13                         /* first coefficient */
#define LAST_PARAMETER 254
#define MAX_POWER 60
#define TWO_PI 6.283185307179586476925286766559

typedef struct { int step, imax, jmax, degree, first, count; } BLOCK;
typedef struct { double f, fx, fy, fxx, fxy, fyy; } VALUE;

static int count_terms(const BLOCK *b)
{
    int i, j, n = 0;
    if (b->step <= 0) return 0;
    for (i = 0; i <= b->imax; i += b->step)
        for (j = 0; j <= b->jmax; j++)
            if (i + j >= 1 && i + j <= b->degree) n++;
    return n;
}

/* Reads both headers. Returns 0 if the table is complete (or empty: a plain conic surface). */
static int read_blocks(const FIXED_DATA5 *FD, BLOCK *shape, BLOCK *phase)
{
    const double *p = FD->param;
    BLOCK *b[2];
    int q, next = FIRST;
    b[0] = shape;
    b[1] = phase;
    memset(shape, 0, sizeof *shape);
    memset(phase, 0, sizeof *phase);
    if (p[1] == 0.0 && p[10] == 0.0) return 0;
    if (p[1] != (double)LAYOUT) return -1;
    for (q = 0; q < 2; q++) {
        int at = 2 + 4 * q, v;
        for (v = 0; v < 4; v++)
            if (!(p[at + v] >= 0.0 && p[at + v] <= 2.0 * MAX_POWER)) return -1;
        b[q]->step = (int)p[at];
        b[q]->imax = (int)p[at + 1];
        b[q]->jmax = (int)p[at + 2];
        b[q]->degree = (int)p[at + 3];
        if (b[q]->imax > MAX_POWER || b[q]->jmax > MAX_POWER) return -1;
        b[q]->first = next;
        b[q]->count = count_terms(b[q]);
        next += b[q]->count;
    }
    if (next > LAST_PARAMETER || p[10] != (double)(next - FIRST) || p[next] != END_MARK) return -1;
    return 0;
}

/* Value, gradient and second derivatives of a polynomial block. */
static void polynomial(const FIXED_DATA5 *FD, const BLOCK *b, double x, double y, VALUE *v)
{
    double px[MAX_POWER + 1], py[MAX_POWER + 1];
    int i, j, at = b->first;
    memset(v, 0, sizeof *v);
    if (b->count == 0) return;
    px[0] = py[0] = 1.0;
    for (i = 1; i <= b->imax; i++) px[i] = px[i - 1] * x;
    for (j = 1; j <= b->jmax; j++) py[j] = py[j - 1] * y;
    for (i = 0; i <= b->imax; i += b->step) {
        double x0 = px[i];
        double x1 = i > 0 ? i * px[i - 1] : 0.0;
        double x2 = i > 1 ? (double)i * (i - 1) * px[i - 2] : 0.0;
        for (j = 0; j <= b->jmax; j++) {
            double c, y0, y1, y2;
            if (i + j < 1 || i + j > b->degree) continue;
            c = FD->param[at++];
            if (c == 0.0) continue;
            y0 = py[j];
            y1 = j > 0 ? j * py[j - 1] : 0.0;
            y2 = j > 1 ? (double)j * (j - 1) * py[j - 2] : 0.0;
            v->f += c * x0 * y0;
            v->fx += c * x1 * y0;
            v->fy += c * x0 * y1;
            v->fxx += c * x2 * y0;
            v->fxy += c * x1 * y1;
            v->fyy += c * x0 * y2;
        }
    }
}

/* Sag and slopes of the whole shape. Returns -1 where the conic base does not exist. */
static int shape_at(const FIXED_DATA5 *FD, const BLOCK *b, double x, double y, VALUE *v)
{
    polynomial(FD, b, x, y, v);
    if (FD->cv != 0.0) {
        double r2 = x * x + y * y;
        double a = 1.0 - (1.0 + FD->k) * FD->cv * FD->cv * r2;
        double s;
        if (a <= 0.0) return -1;
        s = sqrt(a);
        v->f += FD->cv * r2 / (1.0 + s);
        v->fx += FD->cv * x / s;
        v->fy += FD->cv * y / s;
    }
    return 0;
}

/* Micrometres in one lens unit (mm, cm, in, m). */
static double micrometres_per_unit(int unit)
{
    if (unit == 1) return 1.0e4;
    if (unit == 2) return 2.54e4;
    if (unit == 3) return 1.0e6;
    return 1.0e3;
}

static int trace_paraxial(USER_DATA *UD, const FIXED_DATA5 *FD, const BLOCK *shape, const BLOCK *phase)
{
    VALUE s, p;
    double w, dn, pxx, pxy, pyy, l, m;
    UD->ln = 0.0;
    UD->mn = 0.0;
    UD->nn = -1.0;
    if (UD->n == 0.0) return 0;
    polynomial(FD, shape, 0.0, 0.0, &s);
    polynomial(FD, phase, 0.0, 0.0, &p);
    w = FD->wavelength / micrometres_per_unit(FD->unit) / TWO_PI;
    dn = FD->n2 - FD->n1;
    pxx = dn * (FD->cv + s.fxx) - w * p.fxx;
    pxy = dn * s.fxy - w * p.fxy;
    pyy = dn * (FD->cv + s.fyy) - w * p.fyy;
    l = (FD->n1 * UD->l / UD->n - pxx * UD->x - pxy * UD->y) / FD->n2;
    m = (FD->n1 * UD->m / UD->n - pxy * UD->x - pyy * UD->y) / FD->n2;
    UD->n = sqrt(1.0 / (1.0 + l * l + m * m));
    UD->l = l * UD->n;
    UD->m = m * UD->n;
    return 0;
}

static int trace_real(USER_DATA *UD, const FIXED_DATA5 *FD, const BLOCK *shape, const BLOCK *phase)
{
    VALUE s, p;
    double t = 0.0, x = UD->x, y = UD->y, z = UD->z, step = 0.0;
    double h, nx, ny, nz, w, qx, qy, qz, qn, radicand, out;
    int turn, found = 0;

    for (turn = 0; turn < 100; turn++) {
        double slope;
        x = UD->x + t * UD->l;
        y = UD->y + t * UD->m;
        z = UD->z + t * UD->n;
        if (shape_at(FD, shape, x, y, &s)) return FD->surf;
        slope = UD->n - s.fx * UD->l - s.fy * UD->m;
        if (slope == 0.0) return FD->surf;
        step = (z - s.f) / slope;
        if (!(fabs(step) < 1.0e10)) return FD->surf;
        t -= step;
        if (fabs(step) <= 1.0e-14 * (1.0 + fabs(t))) { found = 1; break; }
        /* rounding floor of a high degree polynomial */
        if (turn >= 12 && fabs(step) <= 1.0e-11 * (1.0 + fabs(t))) { found = 1; break; }
    }
    if (!found) return FD->surf;
    x = UD->x + t * UD->l;
    y = UD->y + t * UD->m;
    if (shape_at(FD, shape, x, y, &s)) return FD->surf;
    UD->x = x;
    UD->y = y;
    UD->z = s.f;

    h = 1.0 / sqrt(1.0 + s.fx * s.fx + s.fy * s.fy);
    nx = s.fx * h;
    ny = s.fy * h;
    nz = -h;
    UD->ln = nx;
    UD->mn = ny;
    UD->nn = nz;

    /* Momentum: index times direction. Its part along the surface gains w * grad(phi). After a mirror
       OpticStudio counts the index negative and the direction reversed, so the same line holds. */
    polynomial(FD, phase, x, y, &p);
    w = FD->wavelength / micrometres_per_unit(FD->unit) / TWO_PI;
    UD->path = t + (FD->n1 != 0.0 ? w * p.f / FD->n1 : 0.0);
    qx = FD->n1 * UD->l + w * p.fx;
    qy = FD->n1 * UD->m + w * p.fy;
    qz = FD->n1 * UD->n;
    qn = qx * nx + qy * ny + qz * nz;
    qx -= qn * nx;
    qy -= qn * ny;
    qz -= qn * nz;
    radicand = FD->n2 * FD->n2 - (qx * qx + qy * qy + qz * qz);
    if (radicand <= 0.0) return -FD->surf;
    out = sqrt(radicand);
    /* the direction keeps the side of the surface it was going to */
    if (UD->l * nx + UD->m * ny + UD->n * nz < 0.0) out = -out;
    if (FD->n2 < 0.0) out = -out;
    UD->l = (qx + out * nx) / FD->n2;
    UD->m = (qy + out * ny) / FD->n2;
    UD->n = (qz + out * nz) / FD->n2;
    return 0;
}

/* Lens units multiplied by f: a_ij becomes a_ij f^(1-i-j), b_ij becomes b_ij f^(-i-j). */
static void scale(FIXED_DATA5 *FD, const BLOCK *b, double f, int own_length)
{
    int i, j, at = b->first;
    if (b->count == 0) return;
    for (i = 0; i <= b->imax; i += b->step)
        for (j = 0; j <= b->jmax; j++)
            if (i + j >= 1 && i + j <= b->degree)
                FD->param[at++] *= pow(f, (double)(own_length - i - j));
}

static void parameter_name(int numb, char *s)
{
    static const char *names[] = {
        "Layout", "Sag step X", "Sag max X", "Sag max Y", "Sag degree",
        "Phase step X", "Phase max X", "Phase max Y", "Phase degree", "Coef. count" };
    s[0] = '\0';
    if (numb >= 1 && numb <= 10) strcpy(s, names[numb - 1]);
    else if (numb >= FIRST && numb <= LAST_PARAMETER) {
        int c = numb - FIRST + 1;
        strcpy(s, "Coef. ");
        s[6] = (char)('0' + c / 100);
        s[7] = (char)('0' + c / 10 % 10);
        s[8] = (char)('0' + c % 10);
        s[9] = '\0';
    }
}

EXPORT int CALL UserDefinedSurface5(USER_DATA *UD, FIXED_DATA5 *FD)
{
    BLOCK shape, phase;
    VALUE v;
    int bad, i;

    switch (FD->type) {
    case 0:                              /* name; not rotationally symmetric; not a gradient index */
        UD->string[0] = '\0';
        if (FD->numb == 0) strcpy(UD->string, "etendueXY");
        return 0;
    case 1:
        parameter_name(FD->numb, UD->string);
        return 0;
    case 2:
        UD->string[0] = '\0';
        return 0;
    case 6:
        UD->index = FD->n2;
        UD->dndx = UD->dndy = UD->dndz = 0.0;
        return 0;
    case 7:                              /* default values: a plain conic surface */
        for (i = 0; i <= LAST_PARAMETER; i++) FD->param[i] = 0.0;
        return 0;
    case 8:
    case 9:
        return 0;
    }

    bad = read_blocks(FD, &shape, &phase);
    switch (FD->type) {
    case 3:
        UD->sag1 = UD->sag2 = 0.0;
        if (bad || shape_at(FD, &shape, UD->x, UD->y, &v)) return -1;
        UD->sag1 = UD->sag2 = v.f;
        return 0;
    case 4:
        return bad ? FD->surf : trace_paraxial(UD, FD, &shape, &phase);
    case 5:
        return bad ? FD->surf : trace_real(UD, FD, &shape, &phase);
    case 10:
        if (bad || UD->path == 0.0) return -1;
        scale(FD, &shape, UD->path, 1);
        scale(FD, &phase, UD->path, 0);
        return 0;
    }
    return 0;
}
