import { action, makeObservable, observable, reaction } from "mobx";
import { type ComputedNodeSpec, type NodeKey, nodeKey } from "./computedSpec";
import { type BoundInput, bindInputs, type InputEnv, type ResolvedInputs } from "./inputs";
import { type ComputedOp, pickRuntime } from "./ops";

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
 * - **Aborted, not debounced.** A newer spec or input aborts the run in flight (terminating its
 *   worker), so while a param is dragged the last value's result wins.
 *
 * Change is noticed by a MobX reaction over the spec and the inputs' bindings, so anything they
 * read (config, a column's version, a selection's geometry) triggers a re-key. Whether that leads
 * to work is decided by the key, not by which observable changed.
 */
export class ComputedNodeRun<P, R> {
    status: NodeStatus = "idle";
    /** The last result: for `key`, or for an older key while `stale`. */
    result: R | undefined = undefined;
    /** The key `result` was computed for. */
    key: NodeKey | undefined = undefined;
    /** `result` is for an older key than the current spec and inputs. */
    stale = false;
    error: string | undefined = undefined;
    /**
     * Re-keying is in progress: inputs are loading or the op is running. `result` may still be
     * current (the key can turn out unchanged), so `stale` is not set until the key is known;
     * downstream nodes wait for this to clear rather than read a result that may be superseded.
     */
    pending = false;

    private controller: AbortController | undefined;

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
            pending: observable,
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
            this.controller?.abort();
            this.set({ pending: false });
        };
    }

    private set(
        patch: Partial<Pick<ComputedNodeRun<P, R>, "status" | "result" | "key" | "stale" | "error" | "pending">>,
    ) {
        Object.assign(this, patch);
    }

    private async evaluate(bound: Bound) {
        this.controller?.abort();
        const controller = new AbortController();
        this.controller = controller;
        const { signal } = controller;

        if (!bound) {
            this.set({
                status: "idle",
                result: undefined,
                key: undefined,
                stale: false,
                error: undefined,
                pending: false,
            });
            return;
        }
        if ("error" in bound) {
            this.set({
                status: "error",
                stale: this.result !== undefined,
                error: message(bound.error),
                pending: false,
            });
            return;
        }
        this.set({ pending: true });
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
            // Nothing on screen yet: say so while inputs load. Otherwise keep showing the result
            // until the key says it is out of date.
            if (this.result === undefined) this.set({ status: "running", error: undefined });

            const inputs: ResolvedInputs = {};
            await Promise.all(
                bound.inputs.map(async ([port, b]) => {
                    inputs[port] = await b.load(signal);
                }),
            );
            signal.throwIfAborted();
            const keys = Object.fromEntries(Object.entries(inputs).map(([port, i]) => [port, i.key]));
            const key = nodeKey({ op: op.id, opVersion: op.version, params }, keys);

            if (key.key === this.key?.key) {
                this.set({ status: "done", stale: false, error: undefined, pending: false });
                return;
            }
            const cached = op.cache.get(key.key);
            if (cached !== undefined) {
                this.set({ status: "done", result: cached, key, stale: false, error: undefined, pending: false });
                return;
            }
            this.set({ status: "running", stale: this.result !== undefined, error: undefined });
            const result = await pickRuntime(op)({ signal }, inputs, params);
            signal.throwIfAborted();
            op.cache.set(key.key, result, op.sizeOf?.(result));
            this.set({ status: "done", result, key, stale: false, error: undefined, pending: false });
        } catch (e) {
            if (signal.aborted) return;
            this.set({ status: "error", stale: this.result !== undefined, error: message(e), pending: false });
        }
    }
}
