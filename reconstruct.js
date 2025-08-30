#!/usr/bin/env node
const fs = require("fs");

// ---------------------- Utilities ----------------------

function parseExpression(expr) {
  // Handles raw numbers or functional expressions
  if (/^[0-9a-zA-Z]+$/.test(expr)) return BigInt(expr);

  // Expression-based shares like ADD(...), MUL(...), DIV(...)
  if (expr.startsWith("ADD(")) {
    let [a, b] = expr.slice(4, -1).split(",").map(s => BigInt(s.trim()));
    return a + b;
  } else if (expr.startsWith("MUL(")) {
    let [a, b] = expr.slice(4, -1).split(",").map(s => BigInt(s.trim()));
    return a * b;
  } else if (expr.startsWith("DIV(")) {
    let [a, b] = expr.slice(4, -1).split(",").map(s => BigInt(s.trim()));
    if (b === 0n) throw new Error("Division by zero in share");
    return a / b;
  }

  throw new Error(`Unsupported expression format: ${expr}`);
}

function parseValue(base, value) {
  try {
    if (!/^\d+$/.test(base)) throw new Error("Invalid base");
    let b = parseInt(base, 10);
    if (isNaN(b) || b < 2 || b > 36) throw new Error("Base out of range 2–36");

    if (/^[A-Za-z0-9()]+$/.test(value) && /[A-Za-z]/.test(value) && value.includes("(")) {
      // Functional expression
      return parseExpression(value);
    } else {
      // Raw base number
      return BigInt(parseInt(value, b));
    }
  } catch (e) {
    throw new Error(`Error parsing value (base ${base}, value ${value}): ${e.message}`);
  }
}

// ---------------------- Lagrange ----------------------

function lagrangeInterpolate(shares, k) {
  let secret = 0n;
  for (let i = 0; i < k; i++) {
    let [xi, yi] = shares[i];
    let li = 1n;
    for (let j = 0; j < k; j++) {
      if (i !== j) {
        let [xj] = shares[j];
        li *= -xj;
        li /= (xi - xj);
      }
    }
    secret += yi * li;
  }
  return secret;
}

// ---------------------- Gaussian ----------------------

function gaussianInterpolate(shares, k) {
  let matrix = [];
  let rhs = [];
  for (let i = 0; i < k; i++) {
    let row = [];
    let [x, y] = shares[i];
    let xPow = 1n;
    for (let j = 0; j < k; j++) {
      row.push(xPow);
      xPow *= x;
    }
    matrix.push(row.map(Number)); // Gaussian works with numbers
    rhs.push(Number(y));
  }

  // Gaussian elimination
  let coeffs = gaussSolve(matrix, rhs);
  return BigInt(Math.round(coeffs[0])); // constant term
}

function gaussSolve(A, b) {
  let n = A.length;
  for (let i = 0; i < n; i++) {
    // Pivot
    let maxRow = i;
    for (let k = i + 1; k < n; k++) {
      if (Math.abs(A[k][i]) > Math.abs(A[maxRow][i])) maxRow = k;
    }
    [A[i], A[maxRow]] = [A[maxRow], A[i]];
    [b[i], b[maxRow]] = [b[maxRow], b[i]];

    // Normalize
    let diag = A[i][i];
    if (diag === 0) throw new Error("Singular matrix");
    for (let j = i; j < n; j++) A[i][j] /= diag;
    b[i] /= diag;

    // Eliminate
    for (let k = 0; k < n; k++) {
      if (k !== i) {
        let factor = A[k][i];
        for (let j = i; j < n; j++) A[k][j] -= factor * A[i][j];
        b[k] -= factor * b[i];
      }
    }
  }
  return b;
}

// ---------------------- Recovery Logic ----------------------

function reconstruct(shares, k, method = "lagrange") {
  if (shares.length < k) throw new Error(`Not enough shares: need ${k}, got ${shares.length}`);

  // Try main method
  try {
    return method === "gaussian"
      ? gaussianInterpolate(shares, k)
      : lagrangeInterpolate(shares, k);
  } catch (e) {
    console.warn("Warning: primary reconstruction failed:", e.message);
  }

  // Subset search if multiple corrupt shares
  console.warn("Trying subsets for recovery...");
  let combinations = getCombinations(shares, k);
  for (let combo of combinations) {
    try {
      let candidate =
        method === "gaussian"
          ? gaussianInterpolate(combo, k)
          : lagrangeInterpolate(combo, k);
      return candidate;
    } catch {
      continue;
    }
  }

  throw new Error("Unable to reconstruct: multiple corrupt shares or inconsistent data.");
}

function* getCombinations(arr, k) {
  let n = arr.length;
  let indices = Array.from({ length: k }, (_, i) => i);
  while (true) {
    yield indices.map(i => arr[i]);
    let i = k - 1;
    while (i >= 0 && indices[i] === i + n - k) i--;
    if (i < 0) break;
    indices[i]++;
    for (let j = i + 1; j < k; j++) indices[j] = indices[j - 1] + 1;
  }
}

// ---------------------- Main ----------------------

function main() {
  const args = process.argv.slice(2);
  if (args.length < 1) {
    console.error("Usage: node reconstruct.js <input.json> [--method=gaussian|lagrange]");
    process.exit(1);
  }

  const file = args[0];
  const methodArg = args.find(a => a.startsWith("--method="));
  const method = methodArg ? methodArg.split("=")[1] : "lagrange";

  const data = JSON.parse(fs.readFileSync(file, "utf8"));
  const { n, k } = data.keys;

  let shares = [];
  for (let i = 1; i <= n; i++) {
    if (!data[i]) continue;
    try {
      let val = parseValue(data[i].base, data[i].value);
      shares.push([BigInt(i), val]);
    } catch (e) {
      console.warn(`Skipping invalid share ${i}: ${e.message}`);
    }
  }

  try {
    let secret = reconstruct(shares, k, method);
    console.log("Recovered secret:", secret.toString());
  } catch (e) {
    console.error("Error:", e.message);
  }
}

main();
