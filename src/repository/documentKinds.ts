import { z } from "zod";

/**
 * The kinds of document the project's repository holds, as the repository side sees them: where
 * each kind lives, the summary written as its group's attributes, and which documents may not
 * exist together. Validating a body needs more (for analyses, the op registry), so it happens
 * where the kind is edited, not here. This module stays free of op imports so the repository
 * Worker can use it.
 *
 * Analyses are the only kind for now; v2 views (#792) are expected to be the next.
 */

export const AnalysisSummarySchema = z.object({
    schemaVersion: z.number().int(),
    /** The analysis's node ids. */
    nodes: z.array(z.string()),
    /** The derived tables it writes. */
    tables: z.array(z.string()),
    /** ISO time the analysis was first saved: the oldest keeps its id when analyses join. */
    created: z.string(),
    label: z.string().optional(),
});
export type AnalysisSummary = z.infer<typeof AnalysisSummarySchema>;

/** Documents that may not exist together, and why. */
export type DocumentClash = { documents: string[]; reason: string };

type DocumentKindDef = {
    /** The group that holds every document of the kind, one child group each. */
    prefix: string;
    /** Checked over every document of the kind before a commit, including others' new ones. */
    clash(documents: { id: string; summary: unknown }[]): DocumentClash | undefined;
};

/** The same name in two analyses: node ids and derived tables are unique across the project. */
function analysisClash(documents: { id: string; summary: unknown }[]): DocumentClash | undefined {
    const owners = new Map<string, string>();
    for (const { id, summary } of documents) {
        const parsed = AnalysisSummarySchema.safeParse(summary);
        if (!parsed.success) continue;
        const names = [
            ...parsed.data.nodes.map((n) => [`node "${n}"`, n] as const),
            ...parsed.data.tables.map((t) => [`table "${t}"`, `table\0${t}`] as const),
        ];
        for (const [label, key] of names) {
            const other = owners.get(key);
            if (other !== undefined && other !== id) {
                return { documents: [other, id], reason: `Analyses ${other} and ${id} both have ${label}` };
            }
            owners.set(key, id);
        }
    }
    return undefined;
}

export const documentKinds = {
    analysis: { prefix: "analyses", clash: analysisClash },
} satisfies Record<string, DocumentKindDef>;

export type DocumentKind = keyof typeof documentKinds;
