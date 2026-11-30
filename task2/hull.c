#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include "timer.h"

typedef struct {
    double x, y;
} Point;

typedef struct Node {
    Point p;
    struct Node *next;
    struct Node *prev;
} Node;

static double cross(Point a, Point b, Point c) {
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}

static double dist2(Point a, Point b) {
    double dx = a.x - b.x;
    double dy = a.y - b.y;
    return dx * dx + dy * dy;
}

static int above(Point a, Point b, Point p) {
    return cross(a, b, p) > 0.0;
}

static int below(Point a, Point b, Point p) {
    return cross(a, b, p) < 0.0;
}

static int beyond(Point a, Point b, Point p) {
    if (cross(a, b, p) != 0.0) return 0;
    return dist2(a, p) > dist2(a, b);
}

static int cmp_point(const void *a, const void *b) {
    const Point *p = (const Point *)a;
    const Point *q = (const Point *)b;
    if (p->x < q->x) return -1;
    if (p->x > q->x) return 1;
    if (p->y < q->y) return -1;
    if (p->y > q->y) return 1;
    return 0;
}

static Node *make_node(Point p) {
    Node *n = (Node *)malloc(sizeof(Node));
    if (!n) {
        fprintf(stderr, "malloc failed\n");
        exit(1);
    }
    n->p = p;
    n->next = n;
    n->prev = n;
    return n;
}

static Node *hull_one(Point p) {
    return make_node(p);
}

static Node *hull_two(Point a, Point b) {
    Node *u = make_node(a);
    Node *v = make_node(b);
    u->next = v;
    u->prev = v;
    v->next = u;
    v->prev = u;
    return u;
}

static void find_upper(Node **l, Node **r) {
    for (;;) {
        Node *L = *l;
        Node *R = *r;
        int r_bad_next = above(L->p, R->p, R->next->p) || beyond(L->p, R->p, R->next->p);
        int r_bad_prev = above(L->p, R->p, R->prev->p) || beyond(L->p, R->p, R->prev->p);
        int l_bad_next = above(L->p, R->p, L->next->p) || beyond(R->p, L->p, L->next->p);
        int l_bad_prev = above(L->p, R->p, L->prev->p) || beyond(R->p, L->p, L->prev->p);
        if (!r_bad_next && !r_bad_prev && !l_bad_next && !l_bad_prev) break;
        if (r_bad_next || r_bad_prev) {
            if (r_bad_next)
                *r = R->next;
            else
                *r = R->prev;
        } else {
            if (l_bad_next)
                *l = L->next;
            else
                *l = L->prev;
        }
    }
}

static void find_lower(Node **l, Node **r) {
    for (;;) {
        Node *L = *l;
        Node *R = *r;
        int r_bad_next = below(L->p, R->p, R->next->p) || beyond(L->p, R->p, R->next->p);
        int r_bad_prev = below(L->p, R->p, R->prev->p) || beyond(L->p, R->p, R->prev->p);
        int l_bad_next = below(L->p, R->p, L->next->p) || beyond(R->p, L->p, L->next->p);
        int l_bad_prev = below(L->p, R->p, L->prev->p) || beyond(R->p, L->p, L->prev->p);
        if (!r_bad_next && !r_bad_prev && !l_bad_next && !l_bad_prev) break;
        if (r_bad_next || r_bad_prev) {
            if (r_bad_next)
                *r = R->next;
            else
                *r = R->prev;
        } else {
            if (l_bad_next)
                *l = L->next;
            else
                *l = L->prev;
        }
    }
}

static void free_chain(Node *from_exclusive, Node *to_exclusive) {
    Node *v = from_exclusive->next;
    while (v != to_exclusive) {
        Node *nxt = v->next;
        free(v);
        v = nxt;
    }
}

static Node *merge_hulls(Node *L, Node *R) {
    Node *ltop = L;
    Node *rtop = R;
    find_upper(&ltop, &rtop);

    Node *lbottom = L;
    Node *rbottom = R;
    find_lower(&lbottom, &rbottom);

    free_chain(rtop, rbottom);
    free_chain(lbottom, ltop);

    rtop->next = ltop;
    ltop->prev = rtop;
    lbottom->next = rbottom;
    rbottom->prev = lbottom;

    return rbottom;
}

static Node *build_hull(Point *pts, int lo, int hi) {
    int n = hi - lo;
    if (n == 1)
        return hull_one(pts[lo]);
    if (n == 2)
        return hull_two(pts[lo], pts[lo + 1]);

    int mid = lo + n / 2;
    Node *L = NULL;
    Node *R = NULL;

    #pragma omp task shared(L) if(n > 1000)
    L = build_hull(pts, lo, mid);
    #pragma omp task shared(R) if(n > 1000)
    R = build_hull(pts, mid, hi);
    #pragma omp taskwait

    return merge_hulls(L, R);
}

static void print_hull(Node *h) {
    if (!h) {
        printf("0\n");
        return;
    }
    int cnt = 0;
    Node *v = h;
    do {
        cnt++;
        v = v->next;
    } while (v != h);

    printf("%d\n", cnt);
    v = h;
    do {
        printf("%.10g %.10g\n", v->p.x, v->p.y);
        v = v->next;
    } while (v != h);
}

static void free_hull(Node *h) {
    if (!h) return;
    Node *v = h->next;
    while (v != h) {
        Node *nxt = v->next;
        free(v);
        v = nxt;
    }
    free(h);
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <nthreads>\n", argv[0]);
        return 1;
    }
    int thread_count = (int)strtol(argv[1], NULL, 10);
    if (thread_count < 1) {
        fprintf(stderr, "nthreads must be >= 1\n");
        return 1;
    }

    int N;
    if (scanf("%d", &N) != 1 || N < 1) {
        fprintf(stderr, "bad N\n");
        return 1;
    }

    Point *pts = (Point *)malloc((size_t)N * sizeof(Point));
    if (!pts) {
        fprintf(stderr, "malloc failed\n");
        return 1;
    }
    for (int i = 0; i < N; i++) {
        if (scanf("%lf %lf", &pts[i].x, &pts[i].y) != 2) {
            fprintf(stderr, "bad point %d\n", i);
            return 1;
        }
    }

    qsort(pts, (size_t)N, sizeof(Point), cmp_point);

    double t0, t1;
    GET_TIME(t0);
    Node *hull = NULL;
    #pragma omp parallel num_threads(thread_count)
    {
        #pragma omp single
        hull = build_hull(pts, 0, N);
    }
    GET_TIME(t1);

    print_hull(hull);
    fprintf(stderr, "time=%.6f threads=%d n=%d\n", t1 - t0, thread_count, N);

    free_hull(hull);
    free(pts);
    return 0;
}
