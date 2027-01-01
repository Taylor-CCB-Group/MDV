/// <reference types="vite/client" />
import "./wdyr";
import "./all_css";
import { createElement, type TransitionEvent, useEffect, useMemo, useRef, useState } from "react";
import { createRoot, type Root } from "react-dom/client";
import useBuildInfo from "@/catalog/hooks/useBuildInfo";
import type ChartManager from "@/charts/ChartManager";
import type { DataSource } from "@/charts/charts";
import { workspacePreviewSetting, workspaceRuntimeSetting } from "@/lib/browserSettings";
import { standInListener, standInStartup } from "@/react/workspace/legacy/standInView";
import { noWorkspaceCopies, serverViewStore } from "@/react/workspace/runtime/viewStore";
import { startBrowserTelemetry } from "@/utils/browserTelemetry";
import { diagnoseImportFailure, type ImportProbe } from "@/utils/importFailure";
import { offerOwnTabIfFramed } from "@/utils/ownTabNotice";
import { getProject } from "./ProjectContext";
import { getProjectBootstrapContext, type LoadedProjectRuntime, loadProjectRuntime } from "./projectRuntime";

type CreateMdvPortalFn = typeof import("@/react/react_utils").createMdvPortal;
type ProjectStateHandlerWrapperType = typeof import("@/react/ProjectStateHandler").default;

declare global {
    interface Window {
        mdv: {
            ChartManager: typeof ChartManager | undefined;
            chartManager: ChartManager;
            chartTypes?: any;
            debugChart?: any;
        };
    }
}

type BootstrapDeps = {
    ChartManager: typeof ChartManager;
    chartTypes: any;
    changeURLParam: (key: string, value: string) => void;
    createMdvPortal: CreateMdvPortalFn;
    ProjectStateHandlerWrapper: ProjectStateHandlerWrapperType;
};
let bootstrapDepsPromise: Promise<BootstrapDeps> | null = null;

function loadBootstrapDeps(): Promise<BootstrapDeps> {
    if (!bootstrapDepsPromise) {
        bootstrapDepsPromise = Promise.all([
            import("../charts/ChartManager.js"),
            import("../charts/BaseChart"),
            import("./desktop_index"),
            import("@/react/react_utils"),
            import("@/react/ProjectStateHandler"),
        ]).then(([chartManagerModule, baseChartModule, desktopIndexModule, reactUtilsModule, projectStateModule]) => ({
            ChartManager: chartManagerModule.default,
            chartTypes: baseChartModule.default.types,
            changeURLParam: desktopIndexModule.changeURLParam,
            createMdvPortal: reactUtilsModule.createMdvPortal,
            ProjectStateHandlerWrapper: projectStateModule.default,
        }));
    }
    return bootstrapDepsPromise;
}

type BootstrapStatus =
    | { kind: "loading" }
    | { kind: "ready"; runtime: LoadedProjectRuntime }
    | { kind: "error"; error: unknown };

let stateHandlerContainer: HTMLElement | null = null;
let stateHandlerRoot: Root | null = null;

function LoadState({
    status,
    detail,
    diagnosis,
    copied,
    onCopyDetails,
    isClosing,
    onTransitionEnd,
}: {
    status: BootstrapStatus;
    detail: string;
    /** Why loading failed, when that could be worked out; see `diagnoseImportFailure`. */
    diagnosis?: string;
    copied: boolean;
    onCopyDetails: () => void;
    isClosing: boolean;
    onTransitionEnd: (event: TransitionEvent<HTMLDivElement>) => void;
}) {
    const appTheme = window.mdv?.chartManager?.theme;
    const prefersDark = window.matchMedia("(prefers-color-scheme: dark)").matches;
    const isDark = appTheme ? appTheme === "dark" : prefersDark;
    const progressText =
        status.kind === "loading"
            ? "Fetching datasources, state, and views."
            : "Preparing chart runtime and rendering initial view.";
    const overlayClassName = [
        "fixed inset-0 z-4000 flex items-center justify-center p-6 text-center transition-opacity duration-200",
        isDark ? "bg-slate-900/95" : "bg-slate-50/95",
        isClosing ? "opacity-0 pointer-events-none" : "opacity-100",
    ].join(" ");
    const panelClassName = [
        "w-full max-w-[520px] rounded-xl border px-6 py-5 shadow-2xl",
        isDark
            ? "border-slate-400/25 bg-slate-800/85 text-slate-200"
            : "border-slate-900/10 bg-white/90 text-slate-900",
    ].join(" ");
    const bodyTextClassName = isDark ? "mb-3 text-slate-400" : "mb-3 text-slate-600";
    const trackClassName = [
        "relative h-1.5 overflow-hidden rounded-full",
        isDark ? "bg-slate-700/80" : "bg-slate-300/80",
    ].join(" ");
    const indicatorClassName = [
        "absolute left-0 top-0 h-full w-2/5 rounded-full animate-pulse",
        isDark ? "bg-blue-400" : "bg-blue-600",
    ].join(" ");
    const spinnerClassName = [
        "mx-auto mb-3 h-6 w-6 animate-spin rounded-full border-2 border-slate-400/40",
        isDark ? "border-t-blue-400" : "border-t-blue-600",
    ].join(" ");
    const titleClassName = "mb-2 text-[20px] font-semibold leading-6 tracking-[-0.01em]";
    const progressClassName = `${bodyTextClassName} min-h-[24px] text-[14px] leading-6`;

    return (
        <div
            onTransitionEnd={onTransitionEnd}
            className={overlayClassName}
            style={{ fontFamily: "Roboto, 'Helvetica Neue', Arial, sans-serif" }}
        >
            <div className={panelClassName}>
                {status.kind === "error" ? (
                    <>
                        <h2 className={titleClassName}>Error loading project</h2>
                        {/* Messages often end in a long URL with nowhere to break: let it break anywhere. */}
                        <p
                            className={[
                                "mb-3 max-h-40 overflow-auto whitespace-pre-wrap rounded-md p-2 text-left font-mono text-xs leading-5 wrap-anywhere",
                                isDark ? "bg-slate-900/60 text-slate-300" : "bg-slate-100 text-slate-700",
                            ].join(" ")}
                        >
                            {detail}
                        </p>
                        {diagnosis && (
                            <p className={`${bodyTextClassName} text-left text-[14px] leading-6`}>{diagnosis}</p>
                        )}
                        <p className={`${bodyTextClassName} text-left text-[14px] leading-6`}>
                            If reloading doesn't help, clearing this site's cookies and stored data often does (you may
                            have to sign in again), as can opening the page in a private window.
                        </p>
                        <div className="flex justify-center gap-2">
                            <button
                                type="button"
                                onClick={() => window.location.reload()}
                                className="rounded-md border border-slate-400/50 px-3 py-1.5 text-sm font-medium hover:bg-slate-500/15"
                            >
                                Retry
                            </button>
                            <button
                                type="button"
                                onClick={onCopyDetails}
                                className="rounded-md border border-slate-400/50 px-3 py-1.5 text-sm font-medium hover:bg-slate-500/15"
                            >
                                {copied ? "Copied" : "Copy details"}
                            </button>
                        </div>
                    </>
                ) : (
                    <>
                        <div className={spinnerClassName} />
                        <h2 className={titleClassName}>Loading project...</h2>
                        <p className={progressClassName}>{progressText}</p>
                        <div className={trackClassName}>
                            <div className={indicatorClassName} />
                        </div>
                    </>
                )}
            </div>
        </div>
    );
}

function BootstrapApp({ onComplete }: { onComplete: () => void }) {
    const context = useMemo(() => getProjectBootstrapContext(), []);
    const [status, setStatus] = useState<BootstrapStatus>({ kind: "loading" });
    // nb no longer separately tracking isInitialViewLoaded,
    // we can re-introduce that if e.g. we have more lazy charts (probably not)
    const [initialised, setInitialised] = useState(false);
    const [isClosing, setIsClosing] = useState(false);
    const completeCalledRef = useRef(false);
    const detail = useMemo(() => {
        if (status.kind !== "error") return "";
        if (status.error instanceof Error) return status.error.message;
        return `${status.error}`;
    }, [status]);
    const [diagnosis, setDiagnosis] = useState<{ explanation: string; probe: ImportProbe }>();
    const [copied, setCopied] = useState(false);
    const { buildInfo } = useBuildInfo();

    useEffect(() => {
        setDiagnosis(undefined);
        setCopied(false);
        if (status.kind !== "error") return;
        let cancelled = false;
        void diagnoseImportFailure(status.error).then((result) => {
            if (!result) return;
            console.error("Project failed to load:", detail, "\n", result.explanation, result.probe);
            if (!cancelled) setDiagnosis(result);
        });
        return () => {
            cancelled = true;
        };
    }, [status, detail]);

    const copyDetails = () => {
        const lines = [
            `Error: ${detail}`,
            diagnosis && `Diagnosis: ${diagnosis.explanation}`,
            diagnosis && `Fetched again: ${JSON.stringify(diagnosis.probe)}`,
            `Page: ${window.location.href}`,
            `Build: ${buildInfo.commitHash || "unknown"} (${buildInfo.buildDate || "unknown date"})`,
            `Browser: ${navigator.userAgent}`,
        ];
        void navigator.clipboard
            .writeText(lines.filter(Boolean).join("\n"))
            .then(() => setCopied(true))
            .catch((error) => console.error("Could not copy error details", error));
    };

    useEffect(() => {
        if (context.isPopout) {
            document.title = "MDV popout";
            onComplete();
            return;
        }
        void getProject(Number(context.projectId), context.apiRoot).then((project) => {
            document.title = `MDV - ${project?.name || "unnamed_project"}`;
        });
    }, [context, onComplete]);

    useEffect(() => {
        if (context.isPopout) return;
        let cancelled = false;
        setStatus({ kind: "loading" });
        // Start heavy module loading in parallel with initial data fetch.
        void loadBootstrapDeps();
        void loadProjectRuntime(context)
            .then((runtime) => {
                if (!cancelled) setStatus({ kind: "ready", runtime });
            })
            .catch((error) => {
                if (!cancelled) setStatus({ kind: "error", error });
            });
        return () => {
            cancelled = true;
        };
    }, [context]);

    useEffect(() => {
        if (status.kind !== "ready" || initialised) return;
        const { runtime } = status;
        let cancelled = false;

        void loadBootstrapDeps()
            .then(({ ChartManager, chartTypes, changeURLParam, createMdvPortal, ProjectStateHandlerWrapper }) => {
                window.mdv = {
                    ...(window.mdv ?? {}),
                    ChartManager,
                    chartTypes,
                };

                const labMode = new URLSearchParams(window.location.search).get("layoutLab");
                const workspaceModule =
                    workspacePreviewSetting.get() === "on" && !labMode ? import("@/react/workspace") : undefined;
                // the workspace runtime opens the views and builds their charts, and ChartManager opens none
                const ownRuntime = !!workspaceModule && workspaceRuntimeSetting.get() === "workspace";
                let workspaceStarted = false;
                let graphViewMounted = false;
                const listener = (type: string, cm: ChartManager, data: any) => {
                    if (type === "state_saved") {
                        if (stateHandlerRoot) {
                            stateHandlerRoot.unmount();
                        }

                        if (!stateHandlerContainer) {
                            stateHandlerContainer = document.createElement("div");
                            stateHandlerContainer.id = "mdv_state_handler";
                            document.body.appendChild(stateHandlerContainer);
                        }
                        stateHandlerRoot = createMdvPortal(
                            createElement(ProjectStateHandlerWrapper, {
                                root: runtime.root,
                                data,
                                staticFolder: runtime.staticFolder,
                                permission: runtime.permission,
                            }),
                            stateHandlerContainer,
                            undefined,
                            cm,
                        );
                    }
                    if (type === "view_loaded") {
                        changeURLParam("view", cm.viewManager.current_view);
                        if (workspaceModule && !workspaceStarted) {
                            workspaceStarted = true;
                            void workspaceModule.then(({ startWorkspace }) => startWorkspace(cm));
                        }
                        // the workspace mounts the graph view in its canvas; the legacy UI gets it here
                        if (!workspaceModule && !graphViewMounted) {
                            graphViewMounted = true;
                            void import("@/computed/ui/mountGraphView").then(({ mountGraphView }) =>
                                mountGraphView(cm),
                            );
                        }
                    }
                };

                if (cancelled) return;
                // with the workspace runtime, ChartManager opens only an empty stand-in view (standInView.ts)
                const startup = ownRuntime
                    ? standInStartup(runtime.config, runtime.dataLoader)
                    : { config: runtime.config, dataLoader: runtime.dataLoader };
                const startOwnRuntime = (cm: ChartManager) =>
                    void workspaceModule
                        ?.then(({ startWorkspace }) =>
                            startWorkspace(cm, {
                                initial: runtime.config.initial_view || runtime.config.all_views?.[0] || undefined,
                                galleryOnOpen: !!runtime.config.show_gallery_on_open,
                                editable: runtime.permission,
                                load: (viewId) => runtime.dataLoader.viewLoader(viewId),
                                store: runtime.staticFolder ? noWorkspaceCopies : serverViewStore(runtime.root),
                                shown: (viewId) => changeURLParam("view", viewId),
                            }),
                        )
                        .catch((error) => {
                            // ChartManager opened only the empty stand-in, so nothing would show: the
                            // project opens again in panes, which open the views as before
                            console.error("The workspace runtime could not start; reloading in panes", error);
                            workspaceRuntimeSetting.set("panes");
                            window.location.reload();
                        });
                const chartManager = new ChartManager(
                    "holder",
                    runtime.datasources as DataSource[],
                    startup.dataLoader,
                    startup.config,
                    ownRuntime ? standInListener(listener, startOwnRuntime) : listener,
                );
                // the workspace shows the views, not the panes, which an image of the view would show empty:
                // saving keeps each view's image until the workspace makes its own
                if (workspaceModule) chartManager.viewManager.keepViewImages = true;
                // PROTOTYPE (layout lab): dev builds only, remove with src/react/prototypes/layoutLab
                if (
                    !import.meta.env.PROD &&
                    (labMode === "inhouse" || labMode === "gridstack" || labMode === "tiling" || labMode === "mosaic")
                ) {
                    void import("@/react/prototypes/layoutLab").then(({ startLayoutLab }) =>
                        startLayoutLab(chartManager, labMode),
                    );
                }
                setInitialised(true);
            })
            .catch((error) => {
                if (!cancelled) {
                    setStatus({ kind: "error", error });
                }
            });

        return () => {
            cancelled = true;
        };
    }, [status, initialised]);

    useEffect(() => {
        if (status.kind !== "error" && initialised) {
            setIsClosing(true);
        }
    }, [status, initialised]);

    useEffect(() => {
        if (!isClosing) return;
        const timeout = window.setTimeout(() => {
            if (!completeCalledRef.current) {
                completeCalledRef.current = true;
                onComplete();
            }
        }, 320);
        return () => {
            window.clearTimeout(timeout);
        };
    }, [isClosing, onComplete]);

    const handleTransitionEnd = (event: TransitionEvent<HTMLDivElement>) => {
        if (event.target !== event.currentTarget || event.propertyName !== "opacity") {
            return;
        }
        if (isClosing && !completeCalledRef.current) {
            completeCalledRef.current = true;
            onComplete();
        }
    };

    return (
        <LoadState
            status={status}
            detail={detail}
            diagnosis={diagnosis?.explanation}
            copied={copied}
            onCopyDetails={copyDetails}
            isClosing={isClosing}
            onTransitionEnd={handleTransitionEnd}
        />
    );
}

function start() {
    const holder = document.getElementById("holder");
    if (!holder) {
        throw new Error("Could not find #holder bootstrap container.");
    }

    const bootstrapOverlayContainer = document.createElement("div");
    bootstrapOverlayContainer.id = "mdv_bootstrap_overlay";
    document.body.appendChild(bootstrapOverlayContainer);

    const bootstrapRoot = createRoot(bootstrapOverlayContainer);
    const closeBootstrapOverlay = () => {
        bootstrapRoot.unmount();
        bootstrapOverlayContainer.remove();
    };

    // Before the project loads, so a framed page without isolation explains itself instead of
    // failing on data loading.
    offerOwnTabIfFramed();
    // Started early, so Faro is running for as much of the project load as possible.
    void startBrowserTelemetry();
    bootstrapRoot.render(<BootstrapApp onComplete={closeBootstrapOverlay} />);
}

// In the dev server, an edit to this module (or one only it imports) runs it again, as React
// Fast Refresh accepts it. The app it starts can't be built twice in one page (#706), so reload.
if (import.meta.hot?.data.started) {
    window.location.reload();
} else {
    if (import.meta.hot) import.meta.hot.data.started = true;
    start();
}
