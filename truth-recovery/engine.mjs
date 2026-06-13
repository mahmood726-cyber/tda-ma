// engine.mjs -- TDA persistence core EXTRACTED VERBATIM from tda_ma.html
// (standardize, euclideanDistanceMatrix, UnionFind, computeH0/H1, computePersistence).

function standardize(studies, dimensions) {
  if (!studies || studies.length === 0 || !dimensions || dimensions.length === 0) {
    return [];
  }

  const k = studies.length;
  const d = dimensions.length;

  // Extract values
  const raw = studies.map(s => dimensions.map(dim => {
    const v = s[dim];
    return (typeof v === 'number' && isFinite(v)) ? v : 0;
  }));

  // Compute mean and SD per dimension
  const means = new Array(d).fill(0);
  const sds = new Array(d).fill(0);

  for (let j = 0; j < d; j++) {
    let sum = 0;
    for (let i = 0; i < k; i++) sum += raw[i][j];
    means[j] = sum / k;
  }

  for (let j = 0; j < d; j++) {
    let ssq = 0;
    for (let i = 0; i < k; i++) {
      const diff = raw[i][j] - means[j];
      ssq += diff * diff;
    }
    // Population SD (consistent with z-score normalization)
    sds[j] = Math.sqrt(ssq / k);
  }

  // Z-score: handle SD=0 (constant column -> all zeros)
  const zscores = raw.map(row => {
    return row.map((val, j) => {
      if (sds[j] === 0) return 0;
      return (val - means[j]) / sds[j];
    });
  });

  return zscores;
}
function euclideanDistanceMatrix(points) {
  const k = points.length;
  const dist = Array.from({ length: k }, () => new Array(k).fill(0));

  for (let i = 0; i < k; i++) {
    for (let j = i + 1; j < k; j++) {
      let ssq = 0;
      for (let d = 0; d < points[i].length; d++) {
        const diff = points[i][d] - points[j][d];
        ssq += diff * diff;
      }
      const dij = Math.sqrt(ssq);
      dist[i][j] = dij;
      dist[j][i] = dij;
    }
  }

  return dist;
}
class UnionFind {
  constructor(n) {
    this.parent = Array.from({length: n}, (_, i) => i);
    this.rank = new Array(n).fill(0);
  }
  find(x) {
    if (this.parent[x] !== x) this.parent[x] = this.find(this.parent[x]);
    return this.parent[x];
  }
  union(x, y) {
    const rx = this.find(x), ry = this.find(y);
    if (rx === ry) return false;
    if (this.rank[rx] < this.rank[ry]) this.parent[rx] = ry;
    else if (this.rank[rx] > this.rank[ry]) this.parent[ry] = rx;
    else { this.parent[ry] = rx; this.rank[rx]++; }
    return true;
  }
}

// --- H0: connected components via Rips filtration ---
function computeH0(distMatrix) {
  const k = distMatrix.length;
  if (k === 0) return [];

  // Generate all edges
  const edges = [];
  for (let i = 0; i < k; i++) {
    for (let j = i + 1; j < k; j++) {
      edges.push({ i, j, dist: distMatrix[i][j] });
    }
  }
  // Sort by distance ascending
  edges.sort((a, b) => a.dist - b.dist);

  const uf = new UnionFind(k);
  // Track birth order: each study born at epsilon=0
  // birthOrder[i] = the earliest index in the component containing i
  const birthOrder = Array.from({length: k}, (_, i) => i);

  const features = []; // H0 persistence features

  for (const edge of edges) {
    const ri = uf.find(edge.i);
    const rj = uf.find(edge.j);
    if (ri === rj) continue; // Already connected

    // Determine which component is "younger" (higher birth order = born later conceptually)
    // Use higher min-index as the one that dies
    const minI = birthOrder[ri];
    const minJ = birthOrder[rj];

    // The component with the higher representative index dies
    if (minI < minJ) {
      // Component containing j dies
      features.push({ birth: 0, death: edge.dist, persistence: edge.dist });
    } else {
      // Component containing i dies
      features.push({ birth: 0, death: edge.dist, persistence: edge.dist });
    }

    uf.union(edge.i, edge.j);
    // Update birth order for merged component
    const newRoot = uf.find(edge.i);
    birthOrder[newRoot] = Math.min(minI, minJ);
  }

  // The last surviving component gets death = Infinity
  features.push({ birth: 0, death: Infinity, persistence: Infinity });

  return features;
}
function computeH1(distMatrix) {
  const k = distMatrix.length;
  if (k < 3) return [];

  // Generate all edges and determine max filtration
  // maxFiltration = max pairwise distance (diameter), NOT MST max.
  // H1 cycles can be born/die beyond the MST distance.
  const edges = [];
  let maxFiltration = 0;
  for (let i = 0; i < k; i++) {
    for (let j = i + 1; j < k; j++) {
      edges.push({ i, j, dist: distMatrix[i][j] });
      if (distMatrix[i][j] > maxFiltration) maxFiltration = distMatrix[i][j];
    }
  }
  edges.sort((a, b) => a.dist - b.dist);

  // Build edge index: map (i,j) where i<j to sequential index
  // Only include edges with dist <= maxFiltration (all of them since maxFiltration is the spanning tree max)
  const edgeIndex = new Map();
  const edgeList = []; // {i, j, dist, idx}
  let edgeIdx = 0;
  for (const edge of edges) {
    const key = edge.i + ',' + edge.j;
    edgeIndex.set(key, edgeIdx);
    edgeList.push({ i: edge.i, j: edge.j, dist: edge.dist, idx: edgeIdx });
    edgeIdx++;
  }
  const nEdges = edgeList.length;

  // Generate all triangles (i,j,k) where i<j<m
  // Filtration value = max of the three edge distances
  const triangles = [];
  for (let i = 0; i < k; i++) {
    for (let j = i + 1; j < k; j++) {
      const dij = distMatrix[i][j];
      if (dij > maxFiltration) continue;
      for (let m = j + 1; m < k; m++) {
        const dim = distMatrix[i][m];
        const djm = distMatrix[j][m];
        if (dim > maxFiltration || djm > maxFiltration) continue;
        const filtVal = Math.max(dij, dim, djm);
        triangles.push({ v: [i, j, m], filt: filtVal });
      }
    }
  }
  triangles.sort((a, b) => a.filt - b.filt);

  if (triangles.length === 0) return [];

  // Boundary matrix reduction (Z/2 coefficients)
  // Each triangle's boundary = 3 edges
  // We use sparse column representation: each column is a Set of row indices (edge indices)
  const nTriangles = triangles.length;

  // For each triangle, compute its boundary edges
  function getEdgeKey(a, b) {
    return a < b ? a + ',' + b : b + ',' + a;
  }

  const columns = []; // one per triangle
  for (const tri of triangles) {
    const [a, b, c] = tri.v; // a < b < c
    const e1 = edgeIndex.get(getEdgeKey(b, c)); // edge {b,c}
    const e2 = edgeIndex.get(getEdgeKey(a, c)); // edge {a,c}
    const e3 = edgeIndex.get(getEdgeKey(a, b)); // edge {a,b}
    const col = new Set();
    if (e1 !== undefined) col.add(e1);
    if (e2 !== undefined) col.add(e2);
    if (e3 !== undefined) col.add(e3);
    columns.push(col);
  }

  // Column reduction: for each column, reduce using previous columns
  // low[j] = the lowest (highest index) non-zero row in column j
  // pivotCol[row] = which column has this row as its pivot
  const pivotCol = new Map(); // row -> column index
  const h1Features = [];

  function getLowest(col) {
    if (col.size === 0) return -1;
    let mx = -1;
    for (const r of col) {
      if (r > mx) mx = r;
    }
    return mx;
  }

  function xorSets(a, b) {
    // Symmetric difference (XOR for Z/2)
    const result = new Set(a);
    for (const elem of b) {
      if (result.has(elem)) result.delete(elem);
      else result.add(elem);
    }
    return result;
  }

  for (let j = 0; j < nTriangles; j++) {
    let col = columns[j];
    let low = getLowest(col);

    while (low !== -1 && pivotCol.has(low)) {
      const prevJ = pivotCol.get(low);
      col = xorSets(col, columns[prevJ]);
      low = getLowest(col);
    }

    columns[j] = col; // Store reduced column

    if (low === -1) {
      // Column reduced to zero: this triangle kills a cycle
      // The cycle was born when the last edge of this triangle was added
      // Birth = the filtration value of the edge that completed the cycle
      // (the edge with the highest filtration among the triangle's boundary edges)
      const tri = triangles[j];
      const [a, b, c] = tri.v;
      const edgeDists = [distMatrix[a][b], distMatrix[a][c], distMatrix[b][c]];
      edgeDists.sort((x, y) => x - y);
      const birth = edgeDists[edgeDists.length - 1]; // Last edge to appear
      // But wait — the cycle is born when 2 edges form a path, and dies when the triangle fills it
      // Actually: birth = second-largest edge distance (when cycle forms), death = largest (when triangle fills)
      // No — standard persistence: birth = filtration of the last edge that completes the cycle = edgeDists[2]
      // death = filtration of the triangle = tri.filt = max(edgeDists) = edgeDists[2]
      // That gives persistence 0, which is wrong.
      //
      // Correct approach: the H1 feature is born when the boundary cycle forms (all 3 edges exist)
      // and dies when the triangle fills it. But the triangle's filtration = max edge = when the cycle forms.
      // So a triangle whose edges all appear at the same time creates a cycle with persistence 0.
      //
      // For a non-trivial H1 feature: the cycle is born at max(edge dists of cycle edges),
      // and dies at the triangle's filtration. For a minimal cycle (3 edges), these are the same,
      // so the real H1 features come from cycles that are NOT boundaries of single triangles.
      //
      // In the standard persistence algorithm: the birth of the cycle killed by column j
      // is the filtration of edge 'low' (the pivot row), and death = filtration of triangle j.
      // This is correct because 'low' is the edge whose addition created the cycle.
      // When that edge enters, the other edges in the boundary chain were already present,
      // forming a path — the new edge closes the cycle.
      // The triangle then fills/kills the cycle at its own filtration value.

      // Actually we need to track this properly. In the standard algorithm:
      // - The pivot row 'low' before reduction tells us which edge created the cycle
      // - But we already reduced the column to zero, so we need the original pivot

      // Let me redo: we need the birth from the edge perspective.
      // Re-approach: track when a column reduces to zero
      // Death = triangle filtration, Birth = ?
      // In standard persistence for H1:
      // When column j reduces to zero, it means triangle j is a boundary of a 2-chain,
      // killing an H1 class. The birth of that class was recorded by the unpaired edge
      // that was the pivot. We need the filtration of that pivot edge.

      // But we already reduced col to zero. Let me reconsider...
      // Actually, in the standard algorithm, if a column reduces to zero,
      // that means the 2-simplex is a boundary — it does NOT create or kill a homology class.
      // H1 features are created by edges (1-simplices) that don't reduce to zero in the
      // edge boundary matrix, and killed by triangles whose column has a non-zero pivot.

      // I had it backwards. Let me implement correctly:
      // - When a triangle column does NOT reduce to zero (has pivot), it kills an H1 class.
      //   The H1 class was born at the filtration of the pivot edge, dies at triangle filtration.
      // - When a triangle column reduces to zero, the triangle is redundant (boundary).

      // So this branch (low === -1, column reduced to zero) means NO H1 feature killed.
      // The H1 features come from the else branch below.
    } else {
      // Column has a pivot at row 'low'
      // This triangle kills an H1 cycle. The cycle was born when edge 'low' was added.
      pivotCol.set(low, j);

      const birthFilt = edgeList[low].dist;
      const deathFilt = triangles[j].filt;

      // Only record if persistence > 0 (skip trivial features)
      if (deathFilt - birthFilt > 1e-14) {
        h1Features.push({
          birth: birthFilt,
          death: deathFilt,
          persistence: deathFilt - birthFilt
        });
      }
    }
  }

  // Sort by persistence descending
  h1Features.sort((a, b) => b.persistence - a.persistence);

  return h1Features;
}

// --- Combined persistence computation ---
function computePersistence(distMatrix) {
  const h0 = computeH0(distMatrix);
  const h1 = computeH1(distMatrix);

  // Mark significant features: persistence > 2 * median persistence (per dimension)
  function markSignificant(features) {
    const finite = features.filter(f => isFinite(f.persistence) && f.persistence > 0);
    if (finite.length === 0) return features;
    const sorted = finite.map(f => f.persistence).sort((a, b) => a - b);
    const mid = Math.floor(sorted.length / 2);
    const median = sorted.length % 2 === 1
      ? sorted[mid]
      : (sorted[mid - 1] + sorted[mid]) / 2;
    const threshold = 2 * median;
    return features.map(f => ({
      ...f,
      significant: isFinite(f.persistence) ? f.persistence > threshold : true
    }));
  }

  return {
    h0: markSignificant(h0),
    h1: markSignificant(h1)
  };
}


// markSignificant -- copied VERBATIM from inside computePersistence (the shipped
// significance rule: persistence > 2 * median persistence).
function markSignificant(features) {
  const finite = features.filter(f => isFinite(f.persistence) && f.persistence > 0);
  if (finite.length === 0) return features;
  const sorted = finite.map(f => f.persistence).sort((a, b) => a - b);
  const mid = Math.floor(sorted.length / 2);
  const median = sorted.length % 2 === 1 ? sorted[mid] : (sorted[mid - 1] + sorted[mid]) / 2;
  const threshold = 2 * median;
  return features.map(f => ({ ...f, significant: isFinite(f.persistence) ? f.persistence > threshold : true }));
}

export { computePersistence, standardize, euclideanDistanceMatrix, computeH0, markSignificant };
