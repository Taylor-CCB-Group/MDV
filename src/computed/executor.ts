import { action, makeObservable, observable, reaction } from "mobx";
import { type ComputedNodeSpec, type NodeKey, nodeKey } from "./computedSpec";
import { type BoundInput, bindInputs, type InputEnv, type ResolvedInputs } from "./inputs";
import { type ComputedOp, pickRuntime, type RunProgress } from "./ops";

export type NodeStatus = "idle" | "running" | "done" | "error";

type Bound = { spec: ComputedNodeSpec; inputs: [string, BoundInput][] } | { error: unknown } | undefined;

const message = (e: unknown) => (e instanceof Error ? e.message : String(e));

/**
 * One node, evaluated while something tracks it: `docs/design/computed-columns.md` § Liveness.
 *
 * - **Keyed.** A run's key is the op, its version, the parsed params and the inputs' keys. A key
 *   already in the op's cache is served without running; so is the key of the result on screen.
 * - **Stale while revalidating.** The last result stays in `result`, with `stale` set, until the
 *   newer one arrives.
 * - **Aborted, not debounced.** A newer key aborts the run in flight (terminating its worker), so
 *   while a param is dragged the last value's result wins. A re-evaluation that arrives at the key
 *   already running joins that run rather than restarting it.
 *
 * Change is noticed by a MobX reaction over the spec and the inputs' bindings, so anything they
 * read (config, a column's version, a selection's geometry) triggers a re-key. Whether that leads
 * to work is decided by the key, not by which observable changed. Until the key is known the
 * result on screen is marked stale, since it may be superseded.
 */
export class ComputedNodeRun<P, R> {
    status: NodeStatus = "idle";
    /** The last result: for `key`, or for an older key while `stale`. */
    result: R | undefined = undefined;
    /** The key `result` was computed for. */
    key: NodeKey | undefined = undefined;
    /** `result` may be for an older key than the current spec and inputs. */
    stale = false;
    error: string | undefined = undefined;
    /** Progress of the run in flight, when its op reports any. */
    progress: RunProgress | undefined = undefined;

    /** Only the latest evaluation sets state; earlier ones that are still awaiting drop theirs. */
    private generation = 0;
    /** Input loading of the latest evaluation. */
    private loading: AbortController | undefined;
    /** The op run in flight, shared by every evaluation that arrives at its key. */
    private running: { key: string; controller: AbortController; result: Promise<R> } | undefined;

    constructor(
        readonly op: ComputedOp<P, R>,
        private readonly env: InputEnv,
    ) {
        makeObservable<ComputedNodeRun<P, R>, "set">(this, {
            status: observable,
            result: observable.ref,
            key: observable.ref,
            stale: observable,
            error: observable,
            progress: observable.ref,
            set: action,
        });
    }

    /**
     * Evaluate the node `getSpec` returns, now and whenever it or its inputs change, until the
     * returned function is called (which also aborts the run in flight). `undefined`: nothing to
     * compute; the node goes idle and drops its result.
     */
    track(getSpec: () => ComputedNodeSpec | undefined): () => void {
        const dispose = reaction(
            (): Bound => {
                try {
                    const spec = getSpec();
                    return spec && { spec, inputs: bindInputs(spec, this.env) };
                } catch (error) {
                    return { error };
                }
            },
            (bound) => void this.evaluate(bound),
            { fireImmediately: true },
        );
        return () => {
            dispose();
            this.generation++;
            this.loading?.abort();
            this.abortRun();
        };
    }

    private set(
        patch: Partial<Pick<ComputedNodeRun<P, R>, "status" | "result" | "key" | "stale" | "error" | "progress">>,
    ) {
        Object.assign(this, patch);
    }

    private abortRun() {
        if (!this.running) return;
        this.running.controller.abort();
        this.running = undefined;
        this.set({ progress: undefined });
    }

    /** The run for `key`: the one in flight if it is for this key, else a new one replacing it. */
    private runFor(key: string, inputs: ResolvedInputs, params: P) {
        if (this.running?.key === key) return this.running;
        this.abortRun();
        const op = this.op;
        const controller = new AbortController();
        const progress = (done: number, total: number, phase?: string) => {
            if (this.running?.controller === controller) this.set({ progress: { done, total, phase } });
        };
        const result = pickRuntime(op)({ signal: controller.signal, progress }, inputs, params).then((r) => {
            op.cache.set(key, r, op.sizeOf?.(r)); // a finished result is valid for its key, even if superseded
            return r;
        });
        const run = { key, controller, result };
        this.running = run;
        const settled = () => {
            if (this.running !== run) return;
            this.running = undefined;
            this.set({ progress: undefined });
        };
        result.then(settled, settled);
        return run;
    }

    private async evaluate(bound: Bound) {
        const generation = ++this.generation;
        const current = () => generation === this.generation;
        this.loading?.abort();
        const loading = new AbortController();
        this.loading = loading;

        if (!bound) {
            this.abortRun();
            this.set({ status: "idle", result: undefined, key: undefined, stale: false, error: undefined });
            return;
        }
        if ("error" in bound) {
            this.abortRun();
            this.set({ status: "error", stale: this.result !== undefined, error: message(bound.error) });
            return;
        }
        try {
            const { spec } = bound;
            const op = this.op;
            if (spec.op !== op.id) throw new Error(`Node "${spec.id}" runs "${spec.op}", not "${op.id}"`);
            if (spec.opVersion > op.version) {
                throw new Error(
                    `"${spec.op}" version ${spec.opVersion} was made by a newer MDV (this one has ${op.version})`,
                );
            }
            const params = op.params.parse(spec.params);
            // Until the key is known, what is on screen may be out of date.
            this.set({ status: "running", stale: this.result !== undefined, error: undefined });

            const inputs: ResolvedInputs = {};
            await Promise.all(
                bound.inputs.map(async ([port, b]) => {
                    inputs[port] = await b.load(loading.signal);
                }),
            );
            if (!current()) return;
            const keys = Object.fromEntries(Object.entries(inputs).map(([port, i]) => [port, i.key]));
            const key = nodeKey({ op: op.id, opVersion: op.version, params }, keys);

            if (key.key === this.key?.key) {
                this.abortRun();
                this.set({ status: "done", stale: false, error: undefined });
                return;
            }
            const cached = op.cache.get(key.key);
            if (cached !== undefined) {
                this.abortRun();
                this.set({ status: "done", result: cached, key, stale: false, error: undefined });
                return;
            }
            const result = await this.runFor(key.key, inputs, params).result;
            if (!current()) return;
            this.set({ status: "done", result, key, stale: false, error: undefined });
        } catch (e) {
            if (!current()) return;
            this.set({ status: "error", stale: this.result !== undefined, error: message(e) });
        }
    }
}
