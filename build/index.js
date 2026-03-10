#!/usr/bin/env node
/**
 * JASPAR MCP Server
 * Single-tool server providing access to the JASPAR transcription factor
 * binding profile database (https://jaspar.elixir.no).
 */
import { Server } from '@modelcontextprotocol/sdk/server/index.js';
import { StdioServerTransport } from '@modelcontextprotocol/sdk/server/stdio.js';
import { CallToolRequestSchema, ListToolsRequestSchema, } from '@modelcontextprotocol/sdk/types.js';
import axios from 'axios';
// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------
function txt(data) {
    return {
        content: [{ type: 'text', text: JSON.stringify(data, null, 2) }],
    };
}
function err(msg) {
    return {
        content: [{ type: 'text', text: JSON.stringify({ error: msg }) }],
        isError: true,
    };
}
// ---------------------------------------------------------------------------
// API client
// ---------------------------------------------------------------------------
const BASE_URL = 'https://jaspar.elixir.no/api/v1';
const api = axios.create({
    baseURL: BASE_URL,
    timeout: 30000,
    headers: {
        Accept: 'application/json',
        'User-Agent': 'JASPAR-MCP-Server/1.0.0',
    },
});
function computePWM(pfm, pseudocount = 0.8) {
    const len = pfm.A.length;
    const pwm = { A: [], C: [], G: [], T: [] };
    let maxScore = 0;
    for (let j = 0; j < len; j++) {
        // Add pseudocount
        const rawA = pfm.A[j] + pseudocount;
        const rawC = pfm.C[j] + pseudocount;
        const rawG = pfm.G[j] + pseudocount;
        const rawT = pfm.T[j] + pseudocount;
        // Normalize to PPM
        const total = rawA + rawC + rawG + rawT;
        const ppmA = rawA / total;
        const ppmC = rawC / total;
        const ppmG = rawG / total;
        const ppmT = rawT / total;
        // Log-odds (background = 0.25)
        pwm.A.push(Math.log2(ppmA / 0.25));
        pwm.C.push(Math.log2(ppmC / 0.25));
        pwm.G.push(Math.log2(ppmG / 0.25));
        pwm.T.push(Math.log2(ppmT / 0.25));
        // Max possible score at this position
        maxScore += Math.max(pwm.A[j], pwm.C[j], pwm.G[j], pwm.T[j]);
    }
    return { pwm, maxScore };
}
// ---------------------------------------------------------------------------
// Sequence scanning
// ---------------------------------------------------------------------------
function reverseComplement(seq) {
    const comp = { A: 'T', T: 'A', C: 'G', G: 'C' };
    return seq
        .split('')
        .reverse()
        .map((b) => comp[b.toUpperCase()] || 'N')
        .join('');
}
function scanSequence(sequence, pwm, maxScore, threshold) {
    const seq = sequence.toUpperCase();
    const motifLen = pwm.A.length;
    const hits = [];
    const absThreshold = threshold * maxScore;
    const bases = ['A', 'C', 'G', 'T'];
    const pwmMap = { A: pwm.A, C: pwm.C, G: pwm.G, T: pwm.T };
    // Scan forward strand
    for (let i = 0; i <= seq.length - motifLen; i++) {
        let score = 0;
        let valid = true;
        for (let j = 0; j < motifLen; j++) {
            const base = seq[i + j];
            if (!pwmMap[base]) {
                valid = false;
                break;
            }
            score += pwmMap[base][j];
        }
        if (valid && score >= absThreshold) {
            hits.push({
                position: i + 1, // 1-based
                score: Math.round(score * 1000) / 1000,
                relative_score: Math.round((score / maxScore) * 1000) / 1000,
                matched_sequence: seq.substring(i, i + motifLen),
                strand: '+',
            });
        }
    }
    // Scan reverse strand
    const rcSeq = reverseComplement(seq);
    for (let i = 0; i <= rcSeq.length - motifLen; i++) {
        let score = 0;
        let valid = true;
        for (let j = 0; j < motifLen; j++) {
            const base = rcSeq[i + j];
            if (!pwmMap[base]) {
                valid = false;
                break;
            }
            score += pwmMap[base][j];
        }
        if (valid && score >= absThreshold) {
            // Position on original strand (convert from RC coordinates)
            const origPos = seq.length - i - motifLen + 1;
            hits.push({
                position: origPos,
                score: Math.round(score * 1000) / 1000,
                relative_score: Math.round((score / maxScore) * 1000) / 1000,
                matched_sequence: rcSeq.substring(i, i + motifLen),
                strand: '-',
            });
        }
    }
    // Sort by score descending
    hits.sort((a, b) => b.score - a.score);
    return hits;
}
// ---------------------------------------------------------------------------
// Method handlers
// ---------------------------------------------------------------------------
async function searchMatrices(args) {
    const params = { format: 'json' };
    if (args.tf_name)
        params.name = args.tf_name;
    if (args.species)
        params.species = args.species;
    params.collection = args.collection || 'CORE';
    if (args.tf_class)
        params.tf_class = args.tf_class;
    if (args.tf_family)
        params.tf_family = args.tf_family;
    params.page_size = args.limit || 25;
    const res = await api.get('/matrix/', { params });
    const data = res.data;
    return txt({
        total: data.count ?? data.results?.length ?? 0,
        results: (data.results ?? []).map((m) => ({
            matrix_id: m.matrix_id,
            name: m.name,
            collection: m.collection,
            species: m.species,
            class: m.class,
            family: m.family,
        })),
    });
}
async function getMatrix(args) {
    const matrixId = args.matrix_id;
    if (!matrixId)
        return err('matrix_id is required');
    const res = await api.get(`/matrix/${matrixId}/`);
    const m = res.data;
    return txt({
        matrix_id: m.matrix_id,
        name: m.name,
        collection: m.collection,
        pfm: m.pfm,
        consensus: m.consensus,
        species: m.species,
        class: m.class,
        family: m.family,
        type: m.type,
        uniprot_ids: m.uniprot_ids,
    });
}
async function getPWM(args) {
    const matrixId = args.matrix_id;
    if (!matrixId)
        return err('matrix_id is required');
    const res = await api.get(`/matrix/${matrixId}/`);
    const m = res.data;
    if (!m.pfm)
        return err('No PFM data available for this matrix');
    const { pwm, maxScore } = computePWM(m.pfm);
    return txt({
        matrix_id: m.matrix_id,
        name: m.name,
        pwm,
        max_possible_score: Math.round(maxScore * 1000) / 1000,
        motif_length: pwm.A.length,
    });
}
async function scanSequenceMethod(args) {
    const sequence = args.sequence;
    const matrixId = args.matrix_id;
    if (!sequence)
        return err('sequence is required');
    if (!matrixId)
        return err('matrix_id is required');
    // Validate DNA sequence
    if (!/^[ACGTacgt]+$/.test(sequence)) {
        return err('sequence must contain only A, C, G, T characters');
    }
    const threshold = args.threshold || 0.8;
    const res = await api.get(`/matrix/${matrixId}/`);
    const m = res.data;
    if (!m.pfm)
        return err('No PFM data available for this matrix');
    const { pwm, maxScore } = computePWM(m.pfm);
    const hits = scanSequence(sequence, pwm, maxScore, threshold);
    return txt({
        matrix_id: m.matrix_id,
        name: m.name,
        sequence_length: sequence.length,
        motif_length: pwm.A.length,
        threshold,
        max_possible_score: Math.round(maxScore * 1000) / 1000,
        total_hits: hits.length,
        hits,
    });
}
async function variantImpact(args) {
    const refSequence = args.ref_sequence;
    const altSequence = args.alt_sequence;
    const matrixId = args.matrix_id;
    if (!refSequence)
        return err('ref_sequence is required');
    if (!altSequence)
        return err('alt_sequence is required');
    if (!matrixId)
        return err('matrix_id is required');
    if (!/^[ACGTacgt]+$/.test(refSequence)) {
        return err('ref_sequence must contain only A, C, G, T characters');
    }
    if (!/^[ACGTacgt]+$/.test(altSequence)) {
        return err('alt_sequence must contain only A, C, G, T characters');
    }
    const threshold = args.threshold || 0.8;
    const res = await api.get(`/matrix/${matrixId}/`);
    const m = res.data;
    if (!m.pfm)
        return err('No PFM data available for this matrix');
    const { pwm, maxScore } = computePWM(m.pfm);
    const refHits = scanSequence(refSequence, pwm, maxScore, threshold);
    const altHits = scanSequence(altSequence, pwm, maxScore, threshold);
    const refMaxScore = refHits.length > 0 ? refHits[0].score : 0;
    const altMaxScore = altHits.length > 0 ? altHits[0].score : 0;
    const refHasBinding = refHits.length > 0;
    const altHasBinding = altHits.length > 0;
    let effect;
    if (!refHasBinding && altHasBinding) {
        effect = 'creates_binding';
    }
    else if (refHasBinding && !altHasBinding) {
        effect = 'disrupts_binding';
    }
    else if (refHasBinding && altHasBinding) {
        const scoreDiff = altMaxScore - refMaxScore;
        if (Math.abs(scoreDiff) < 0.5) {
            effect = 'no_effect';
        }
        else if (scoreDiff > 0) {
            effect = 'increases_binding';
        }
        else {
            effect = 'decreases_binding';
        }
    }
    else {
        effect = 'no_effect';
    }
    return txt({
        matrix_id: m.matrix_id,
        name: m.name,
        threshold,
        ref_hits: refHits.length,
        alt_hits: altHits.length,
        ref_max_score: Math.round(refMaxScore * 1000) / 1000,
        alt_max_score: Math.round(altMaxScore * 1000) / 1000,
        score_difference: Math.round((altMaxScore - refMaxScore) * 1000) / 1000,
        effect,
        ref_binding_sites: refHits,
        alt_binding_sites: altHits,
    });
}
function listCollections() {
    const collections = [
        { name: 'CORE', description: 'Curated, non-redundant set of TF binding profiles' },
        { name: 'UNVALIDATED', description: 'Computationally derived or low-confidence profiles' },
        { name: 'PHYLOFACTS', description: 'Phylogenetically conserved motifs' },
        { name: 'CNE', description: 'Conserved non-coding element associated profiles' },
        { name: 'POLII', description: 'RNA Polymerase II related profiles' },
        { name: 'FAM', description: 'TF family-level binding profiles' },
        { name: 'SPLICE', description: 'Splice site associated profiles' },
    ];
    return txt({ collections });
}
async function listSpecies() {
    const res = await api.get('/species/', { params: { format: 'json' } });
    return txt({
        total: res.data.count ?? res.data.results?.length ?? 0,
        species: res.data.results ?? res.data,
    });
}
// ---------------------------------------------------------------------------
// Server setup
// ---------------------------------------------------------------------------
const METHODS = [
    'search_matrices',
    'get_matrix',
    'get_pwm',
    'scan_sequence',
    'variant_impact',
    'list_collections',
    'list_species',
];
const server = new Server({ name: 'jaspar-server', version: '1.0.0' }, { capabilities: { tools: {} } });
server.setRequestHandler(ListToolsRequestSchema, async () => ({
    tools: [
        {
            name: 'jaspar_data',
            description: 'Query the JASPAR database for transcription factor binding profiles (matrices), compute position weight matrices (PWMs), scan DNA sequences for TF binding sites, and assess variant impact on TF binding. Choose a method and supply its parameters.',
            inputSchema: {
                type: 'object',
                properties: {
                    method: {
                        type: 'string',
                        enum: METHODS,
                        description: [
                            'search_matrices - Search TF binding profiles by name, species, collection, class, or family',
                            'get_matrix - Get a specific matrix by JASPAR ID (e.g., MA0139.1)',
                            'get_pwm - Compute and return the position weight matrix (log-odds scores) for a matrix',
                            'scan_sequence - Scan a DNA sequence for TF binding sites using a matrix',
                            'variant_impact - Compare ref vs alt sequences to assess variant effect on TF binding',
                            'list_collections - List available JASPAR collections with descriptions',
                            'list_species - List available species with taxonomy IDs',
                        ].join('\n'),
                    },
                    matrix_id: {
                        type: 'string',
                        description: 'JASPAR matrix ID (e.g., "MA0139.1"). For get_matrix, get_pwm, scan_sequence, variant_impact.',
                    },
                    tf_name: {
                        type: 'string',
                        description: 'Transcription factor name to search (e.g., "CTCF"). For search_matrices.',
                    },
                    species: {
                        type: 'string',
                        description: 'Taxonomy ID (e.g., "9606" for human). For search_matrices.',
                    },
                    collection: {
                        type: 'string',
                        description: 'JASPAR collection (default: "CORE"). For search_matrices.',
                    },
                    tf_class: {
                        type: 'string',
                        description: 'TF structural class. For search_matrices.',
                    },
                    tf_family: {
                        type: 'string',
                        description: 'TF family. For search_matrices.',
                    },
                    sequence: {
                        type: 'string',
                        description: 'DNA sequence to scan (A/C/G/T only). For scan_sequence.',
                    },
                    ref_sequence: {
                        type: 'string',
                        description: 'Reference DNA sequence. For variant_impact.',
                    },
                    alt_sequence: {
                        type: 'string',
                        description: 'Alternate DNA sequence. For variant_impact.',
                    },
                    threshold: {
                        type: 'number',
                        description: 'Score threshold as fraction of max possible score (default: 0.8). For scan_sequence, variant_impact.',
                    },
                    limit: {
                        type: 'integer',
                        description: 'Max results to return (default: 25). For search_matrices.',
                    },
                },
                required: ['method'],
            },
        },
    ],
}));
server.setRequestHandler(CallToolRequestSchema, async (request) => {
    if (request.params.name !== 'jaspar_data') {
        return err(`Unknown tool: ${request.params.name}`);
    }
    const args = (request.params.arguments ?? {});
    const method = args.method;
    try {
        switch (method) {
            case 'search_matrices':
                return await searchMatrices(args);
            case 'get_matrix':
                return await getMatrix(args);
            case 'get_pwm':
                return await getPWM(args);
            case 'scan_sequence':
                return await scanSequenceMethod(args);
            case 'variant_impact':
                return await variantImpact(args);
            case 'list_collections':
                return listCollections();
            case 'list_species':
                return await listSpecies();
            default:
                return err(`Unknown method: ${method}. Valid: ${METHODS.join(', ')}`);
        }
    }
    catch (e) {
        const axErr = e;
        if (axErr.response) {
            return err(`JASPAR API ${axErr.response.status}: ${axErr.response.statusText}`);
        }
        return err(e instanceof Error ? e.message : String(e));
    }
});
async function main() {
    const transport = new StdioServerTransport();
    await server.connect(transport);
    console.error('JASPAR MCP Server running on stdio');
}
main().catch((e) => {
    console.error('Server error:', e);
    process.exit(1);
});
