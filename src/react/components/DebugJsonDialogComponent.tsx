//import BaseChart from "@/charts/BaseChart";
import JsonView from "react18-json-view";
import "react18-json-view/src/style.css";
// If dark mode is needed, import `dark.css`.
import "react18-json-view/src/dark.css";
import { observer } from "mobx-react-lite";
import { type ReactNode, useEffect, useMemo, useState } from "react";
import { useDebounce } from "use-debounce";
import "../../utilities/css/JsonDialogStyles.css";
import ClearIcon from "@mui/icons-material/Clear";
import { Box, Button, Divider, IconButton, InputAdornment, Link, Paper, TextField, Typography } from "@mui/material";
import type BaseChart from "@/charts/BaseChart";
import { Accordion, AccordionContent, AccordionItem, AccordionTrigger } from "@/components/ui/accordion";
import { browserSettings, isSettingListed, type SettingSection, settingSection } from "@/lib/browserSettings";
import type ValidationFindingsStore from "@/lib/ValidationFindingsStore";
import type { ValidationFinding } from "@/lib/ValidationFindingsStore";
import { DEBUG_JSON_REPORT_MESSAGE, MDV_EMAIL } from "@/utilities/constants";
import { ChartProvider } from "../context";
import { useChartManager } from "../hooks";
import BrowserSettingsSection, { browserSettingMatchesQuery, ChoiceSettingControl } from "./BrowserSettingsSection";
import CustomTooltip from "./CustomTooltip";
import { DatasourceFindings, SpatialStoresQuality, useHasSpatialStores } from "./DataQualitySection";
import { filterJSON, filterJsonSection, type JsonSection, matchesQuery, splitJsonSections } from "./debugDialogSearch";
import { AbstractComponent, collectDisposers } from "./SettingsDialogComponent";

type DataLoaderFaultMode = "empty" | "corrupt" | "timeout";

const DATA_LOADER_FAULT_STORAGE_KEY = "mdvDataLoaderFault";

function setDataLoaderFaultMode(mode: DataLoaderFaultMode | null) {
    try {
        if (!mode) {
            window.sessionStorage.removeItem(DATA_LOADER_FAULT_STORAGE_KEY);
            return true;
        }
        window.sessionStorage.setItem(
            DATA_LOADER_FAULT_STORAGE_KEY,
            JSON.stringify({
                mode,
                delayMs: 10_000,
                createdAt: Date.now(),
            }),
        );
        return true;
    } catch (error) {
        console.warn("Failed to write data loader fault config", error);
        return false;
    }
}

function omitValidationFindings(json: any) {
    if (typeof json !== "object" || json === null || !("validationFindings" in json)) {
        return json;
    }
    const { validationFindings: _validationFindings, ...jsonWithoutValidationFindings } = json;
    return jsonWithoutValidationFindings;
}

function formatSeenAt(timestamp: number) {
    return new Date(timestamp).toISOString();
}

function issuePathLabel(path: string) {
    return path || "(root)";
}

/** How many values a nested object or array may hold and still start open, when they are all plain values. */
const SMALL_NODE_SIZE = 4;

const isPlainValue = (value: unknown) => value === null || typeof value !== "object";

/**
 * How the JSON views open. The top level is open; below it, a node starts closed unless it is a few plain
 * values (a range, a pair of coordinates), which take a line either way. Closed nodes show how many entries
 * they hold, and long strings are cut short. A filtered view opens everything, since the filter (the view's own
 * or the dialog's search) has already pruned it to the matches.
 */
function jsonViewProps(filtered: boolean) {
    return {
        collapsed: filtered ? false : startsCollapsed,
        displaySize: "collapsed" as const,
        collapseStringsAfterLength: 200,
    };
}

/**
 * The view resets a node's open state whenever `collapsed` changes, so this is one function for every
 * render: one made per render would close the nodes someone had opened.
 */
function startsCollapsed({
    node,
    depth,
    size,
}: {
    node: Record<string, unknown> | unknown[];
    depth: number;
    size: number;
}) {
    return depth > 1 && !(size <= SMALL_NODE_SIZE && Object.values(node).every(isPlainValue));
}

function FindingDetailsJson({ label, value }: { label: string; value: unknown }) {
    return (
        <Box
            component="details"
            sx={{
                mt: 1,
                "& summary": {
                    cursor: "pointer",
                    fontWeight: 600,
                },
            }}
        >
            <summary>{label}</summary>
            <JsonView
                src={value}
                style={{
                    fontSize: "0.8125rem",
                    fontFamily: "ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace",
                    padding: "8px",
                }}
                {...jsonViewProps(false)}
            />
        </Box>
    );
}

function ValidationFindingCard({ finding }: { finding: ValidationFinding }) {
    const latest = finding.latest;

    return (
        <Box
            sx={{
                border: "1px solid var(--border_menu_bar_color)",
                borderRadius: "8px",
                p: 1.5,
                mb: 1,
            }}
        >
            <Box sx={{ display: "flex", flexWrap: "wrap", alignItems: "baseline", gap: 1 }}>
                <Typography sx={{ fontWeight: 700 }}>{finding.subject}</Typography>
                <Typography variant="body2" sx={{ opacity: 0.75 }}>
                    Repeated {finding.count} {finding.count === 1 ? "time" : "times"}
                </Typography>
                <Typography variant="body2" sx={{ opacity: 0.75 }}>
                    Latest: {formatSeenAt(finding.lastSeenAt)}
                </Typography>
            </Box>
            <Box sx={{ mt: 1 }}>
                {latest?.issues?.length ? (
                    latest.issues.map((issue, index) => (
                        <Box
                            // biome-ignore lint/suspicious/noArrayIndexKey: index disambiguates repeated issues
                            key={`${issue.path}-${issue.message}-${index}`}
                            sx={{
                                borderLeft: "3px solid #f2c94c",
                                pl: 1,
                                mb: 1,
                            }}
                        >
                            <Typography
                                variant="body2"
                                sx={{
                                    fontFamily: "ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace",
                                    fontWeight: 600,
                                }}
                            >
                                {issuePathLabel(issue.path)}
                                {issue.code ? ` (${issue.code})` : ""}
                            </Typography>
                            <Typography variant="body2">{issue.message}</Typography>
                        </Box>
                    ))
                ) : (
                    <Typography variant="body2">No issue details recorded.</Typography>
                )}
            </Box>
            {latest?.rawConfig !== undefined && <FindingDetailsJson label="Raw config" value={latest.rawConfig} />}
            {latest?.details !== undefined && <FindingDetailsJson label="Details" value={latest.details} />}
        </Box>
    );
}

function ValidationFindingGroup({
    title,
    findingsBySubject,
}: {
    title: string;
    findingsBySubject: Record<string, ValidationFinding[]>;
}) {
    const entries = Object.entries(findingsBySubject).sort(([a], [b]) => a.localeCompare(b));
    if (entries.length === 0) return null;

    const totalFindings = entries.reduce((sum, [, findings]) => sum + findings.length, 0);

    return (
        <Box sx={{ mb: 2 }}>
            <Typography variant="subtitle1" sx={{ fontWeight: 700, mb: 1 }}>
                {title} ({totalFindings})
            </Typography>
            {entries.map(([subject, findings]) => {
                const repeatCount = findings.reduce((sum, finding) => sum + finding.count, 0);
                return (
                    <Box key={subject} sx={{ mb: 1.5 }}>
                        <Typography variant="body2" sx={{ mb: 0.75, opacity: 0.8 }}>
                            {subject}: {findings.length} grouped {findings.length === 1 ? "finding" : "findings"},{" "}
                            {repeatCount} total {repeatCount === 1 ? "report" : "reports"}
                        </Typography>
                        {findings.map((finding) => (
                            <ValidationFindingCard key={finding.signature} finding={finding} />
                        ))}
                    </Box>
                );
            })}
        </Box>
    );
}

/** Chart configs that failed validation; datasource findings are listed per datasource above them. */
export const ChartFindingsSection = observer(function ChartFindingsSection({
    validationFindings,
}: {
    validationFindings?: ValidationFindingsStore;
}) {
    const charts = validationFindings?.snapshot.charts ?? {};
    const count = Object.values(charts).reduce((sum, findings) => sum + findings.length, 0);
    if (!validationFindings || count === 0) {
        return <Typography>No chart config issues recorded.</Typography>;
    }

    return (
        <>
            <Box sx={{ display: "flex", alignItems: "center", justifyContent: "space-between", gap: 2, mb: 1 }}>
                <Typography>
                    Chart types with issues: <strong>{Object.keys(charts).length}</strong>
                </Typography>
                <Button variant="outlined" size="small" onClick={() => validationFindings.clearCharts()}>
                    Clear
                </Button>
            </Box>
            <ValidationFindingGroup title="Charts" findingsBySubject={charts} />
        </>
    );
});

const PREFERENCES_TITLE = "Preferences";
const DATA_QUALITY_TITLE = "Data quality";
const DATA_QUALITY_KEYWORDS = [
    "datasource columns values labels",
    "SpatialData store issues pyramid chunks length unit dismissed",
    "Chart configs validation issues findings",
];
const DATA_GROUP_TITLE = "Data";
const NO_KEYS: readonly string[] = [];
const DEBUG_GROUP_TITLE = "Debug and diagnostics";
const TECHNICAL_SETTINGS_TITLE = "Technical settings";

/**
 * An accordion section of the dialog, styled like the folders in the chart settings dialog. While a search
 * is active it opens by default (so matches are visible); the user can still toggle it, and those choices
 * are reset when the search changes. Content stays mounted while closed.
 */
function DebugSection({
    id,
    title,
    defaultExpanded = false,
    searching,
    expandedById,
    setExpanded,
    children,
}: {
    id: string;
    title: string;
    defaultExpanded?: boolean;
    children: ReactNode;
} & SectionControlProps) {
    const expanded = expandedById[id] ?? (searching || defaultExpanded);
    return (
        <Paper
            variant="outlined"
            className="w-full"
            sx={{
                backgroundColor: (theme) =>
                    theme.palette.mode === "dark" ? "rgba(255,255,255,0.03)" : "rgba(0,0,0,0.02)",
                borderColor: (theme) => theme.palette.divider,
                borderWidth: 1,
                borderStyle: "solid",
                borderRadius: 1,
                overflow: "hidden",
                paddingX: 2,
                paddingBottom: 0,
                mb: 1,
            }}
        >
            <Accordion
                type="single"
                collapsible
                className="w-full"
                value={expanded ? id : ""}
                onValueChange={(value) => setExpanded(id, value === id)}
            >
                <AccordionItem value={id} className="border-b-0">
                    <AccordionTrigger>{title}</AccordionTrigger>
                    {/* forceMount keeps the content (and its state) mounted while closed; Radix doesn't hide it then, so do it here. */}
                    <AccordionContent forceMount hidden={!expanded}>
                        {children}
                    </AccordionContent>
                </AccordionItem>
            </Accordion>
        </Paper>
    );
}

type SectionControlProps = {
    searching: boolean;
    expandedById: Record<string, boolean>;
    setExpanded: (id: string, expanded: boolean) => void;
};

/** A JSON section with its own filter box; a group renders its children as nested sections. */
function JsonSectionView({
    section,
    idPrefix,
    ...sectionProps
}: { section: JsonSection; idPrefix: string } & SectionControlProps) {
    const id = `${idPrefix}${section.title}`;
    if (section.children) {
        return (
            <DebugSection id={id} title={section.title} {...sectionProps}>
                {section.children.map((child) => (
                    <JsonSectionView key={child.title} section={child} idPrefix={`${id}/`} {...sectionProps} />
                ))}
            </DebugSection>
        );
    }
    return (
        <DebugSection id={id} title={section.title} {...sectionProps}>
            <FilteredJson json={section.json} pruned={section.pruned} />
        </DebugSection>
    );
}

/** The sections that match `query`, each cut down to its matches. */
function filterSections(sections: readonly JsonSection[], query: string) {
    return sections.flatMap((section) => {
        const filtered = filterJsonSection(section, query);
        return filtered ? [filtered] : [];
    });
}

/** `pruned`: the dialog's search has already cut `json` down to its matches, so it opens whole. */
function FilteredJson({ json, pruned = false }: { json: unknown; pruned?: boolean }) {
    const [filter, setFilter] = useState("");
    const [debouncedFilter] = useDebounce(filter, 300);
    const filtered = useMemo(
        () => (typeof json === "object" && json !== null ? filterJSON(json, debouncedFilter) : json),
        [json, debouncedFilter],
    );
    return (
        <>
            <TextField
                fullWidth
                size="small"
                variant="outlined"
                label="Filter"
                value={filter}
                onChange={(e) => setFilter(e.target.value)}
                sx={{ mb: 1 }}
            />
            <JsonView
                src={filtered}
                style={{
                    fontSize: "0.875rem",
                    fontFamily: "ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace",
                    padding: "10px",
                }}
                {...jsonViewProps(pruned || debouncedFilter.trim().length > 0)}
            />
        </>
    );
}

const DebugJsonDialogComponent = observer(function DebugJsonDialogComponent({
    json,
    header,
    showValidationSection = false,
    chartPanel,
    groupKeys,
    dataKeys = NO_KEYS,
    jsonTitle,
    chart,
}: {
    json: any;
    header?: string;
    showValidationSection?: boolean;
    /**
     * Show `json` whole, as one JSON view under this title, open and just below the chart status, instead of
     * splitting it into a section per top-level key under Debug and diagnostics. For a chart's config.
     */
    jsonTitle?: string;
    /** Top-level keys of `json` to show as groups of sections (e.g. `project: { datasources, views, state }`). */
    groupKeys?: readonly string[];
    /** Top-level keys of `json` listed under Data, beside Data quality, rather than under Debug and diagnostics. */
    dataKeys?: readonly string[];
    /** The chart's own status and problems (`BaseChart.getDebugPanel`), shown first. */
    chartPanel?: ReactNode;
    /**
     * Set for a chart's dialog. That shows the chart's status, its technical settings (`getDebugSettings`) and
     * its config; not the project-wide Preferences or Debug and diagnostics.
     */
    chart?: BaseChart<any>;
}) {
    const [search, setSearch] = useState("");
    const [debouncedSearch] = useDebounce(search, 300); //why is this returning a tuple?
    const query = debouncedSearch.trim();
    const searching = query.length > 0;
    // The user's own open/close choices; reset whenever the search changes, so matches open by default.
    const [expandedState, setExpandedState] = useState<{ query: string; byId: Record<string, boolean> }>({
        query: "",
        byId: {},
    });
    const expandedById = expandedState.query === query ? expandedState.byId : {};
    const setExpanded = (id: string, expanded: boolean) =>
        setExpandedState({ query, byId: { ...expandedById, [id]: expanded } });

    // A search matching a group's own name shows everything in it.
    const debugQuery = matchesQuery(query, DEBUG_GROUP_TITLE) ? "" : query;
    const dataQuery = matchesQuery(query, DATA_GROUP_TITLE) ? "" : query;

    const { validationFindings } = useChartManager();
    const jsonSections = useMemo(
        () => (jsonTitle ? [] : splitJsonSections(omitValidationFindings(json), groupKeys)),
        [json, groupKeys, jsonTitle],
    );
    const wholeJson = useMemo(
        () => (jsonTitle ? filterJsonSection({ title: jsonTitle, json: omitValidationFindings(json) }, query) : null),
        [json, jsonTitle, query],
    );
    const dataJsonSections = useMemo(
        () =>
            filterSections(
                jsonSections.filter((section) => dataKeys.includes(section.title)),
                dataQuery,
            ),
        [jsonSections, dataKeys, dataQuery],
    );
    const debugJsonSections = useMemo(
        () =>
            filterSections(
                jsonSections.filter((section) => !dataKeys.includes(section.title)),
                debugQuery,
            ),
        [jsonSections, dataKeys, debugQuery],
    );
    // Data quality shows whole when the search names it or its group; otherwise only if one of its settings matches.
    const dataQualityQuery = matchesQuery(dataQuery, DATA_QUALITY_TITLE, ...DATA_QUALITY_KEYWORDS) ? "" : query;
    // Not memoised: listing reacts to the feature-previews setting (this component is an observer).
    const settingsIn = (section: SettingSection, sectionTitle: string, sectionQuery: string) =>
        browserSettings.filter(
            (setting) =>
                settingSection(setting) === section &&
                isSettingListed(setting) &&
                (matchesQuery(sectionQuery, sectionTitle) || browserSettingMatchesQuery(setting, sectionQuery)),
        );
    const preferenceSettings = settingsIn("preferences", PREFERENCES_TITLE, query);
    const dataQualitySettings = settingsIn("dataQuality", DATA_QUALITY_TITLE, dataQualityQuery);
    const technicalBrowserSettings = settingsIn("technical", TECHNICAL_SETTINGS_TITLE, debugQuery);
    const technicalSettings = useMemo(() => chart?.getDebugSettings?.() ?? [], [chart]);
    useEffect(() => {
        const disposers = collectDisposers(technicalSettings);
        return () => {
            for (const dispose of disposers) dispose();
        };
    }, [technicalSettings]);
    const filteredTechnicalSettings = useMemo(
        () =>
            matchesQuery(query, TECHNICAL_SETTINGS_TITLE)
                ? technicalSettings
                : technicalSettings.filter((setting) => matchesQuery(query, setting.label)),
        [technicalSettings, query],
    );
    // If there are validation issues when the dialog opens, lead with Data quality instead of Preferences, and
    // open the parts that have them. Captured once, so that clearing the findings doesn't rearrange the dialog
    // under the user.
    const [findingsOnOpen] = useState(() => {
        const snapshot = validationFindings?.snapshot;
        return {
            datasources: Object.keys(snapshot?.datasources ?? {}).length > 0,
            charts: Object.keys(snapshot?.charts ?? {}).length > 0,
        };
    });
    const showFindingsFirst = showValidationSection && (findingsOnOpen.datasources || findingsOnOpen.charts);
    const injectFaultAndReload = (mode: DataLoaderFaultMode) => {
        if (setDataLoaderFaultMode(mode)) {
            window.location.reload();
        }
    };

    const sectionProps = { searching, expandedById, setExpanded };
    const showChartPanel = Boolean(chartPanel) && matchesQuery(query, "Chart status");
    const showReport = matchesQuery(debugQuery, "Report an issue or a bug", MDV_EMAIL, ...DEBUG_JSON_REPORT_MESSAGE);
    const showFaultInjection = matchesQuery(
        debugQuery,
        "Fault Injection",
        "get_data return empty data corrupt data timeout",
    );
    // a chart's dialog is about that chart; the project-wide sections are in the main Settings dialog
    const showBrowserSettings = !chart && preferenceSettings.length > 0;
    const showTechnicalSettings = filteredTechnicalSettings.length > 0;
    const hasSpatialStores = useHasSpatialStores();
    const showDataQuality =
        !chart && showValidationSection && (dataQualityQuery === "" || dataQualitySettings.length > 0);
    const showTechnicalBrowserSettings = !chart && technicalBrowserSettings.length > 0;
    const showDataGroup = !chart && (showDataQuality || dataJsonSections.length > 0);
    const showDebugGroup =
        !chart && (showReport || showFaultInjection || showTechnicalBrowserSettings || debugJsonSections.length > 0);
    const nothingMatches =
        searching &&
        !showChartPanel &&
        !showTechnicalSettings &&
        !wholeJson &&
        !showBrowserSettings &&
        !showDataGroup &&
        !showDebugGroup;

    return (
        <div className="w-full max-h-[80vh] overflow-auto" style={{ userSelect: "text" }}>
            {header && <h2 className="text-lg font-semibold mb-4">{header}</h2>}
            <Box sx={{ p: 1 }}>
                <TextField
                    autoFocus
                    fullWidth
                    size="small"
                    variant="outlined"
                    label="Search Settings, Sections and Data"
                    value={search}
                    onChange={(e) => setSearch(e.target.value)}
                    sx={{ backgroundColor: "transparent" }}
                    slotProps={{
                        input: {
                            endAdornment:
                                search.length > 0 ? (
                                    <InputAdornment position="end">
                                        <IconButton
                                            aria-label="clear search"
                                            onMouseDown={(e) => e.preventDefault()}
                                            onClick={() => setSearch("")}
                                        >
                                            <ClearIcon />
                                        </IconButton>
                                    </InputAdornment>
                                ) : null,
                        },
                    }}
                />
            </Box>
            {nothingMatches && (
                <Typography variant="body1" color="text.secondary" sx={{ marginTop: 1, p: 1 }}>
                    Nothing matches your search.
                </Typography>
            )}
            <Divider sx={{ marginY: 0.75, opacity: 0.6 }} />
            {showChartPanel && (
                <DebugSection id="chart-status" title="Chart status" defaultExpanded {...sectionProps}>
                    {chartPanel}
                </DebugSection>
            )}
            {chart && showTechnicalSettings && (
                <DebugSection
                    id="technical-settings"
                    title={TECHNICAL_SETTINGS_TITLE}
                    defaultExpanded
                    {...sectionProps}
                >
                    <ChartProvider chart={chart}>
                        {filteredTechnicalSettings.map((setting) => (
                            <AbstractComponent key={`${setting.type}:${setting.label}`} props={setting} />
                        ))}
                    </ChartProvider>
                </DebugSection>
            )}
            {wholeJson && (
                <DebugSection id="json" title={wholeJson.title} defaultExpanded {...sectionProps}>
                    <FilteredJson json={wholeJson.json} pruned={wholeJson.pruned} />
                </DebugSection>
            )}
            {showBrowserSettings && (
                <DebugSection
                    id="preferences"
                    title={PREFERENCES_TITLE}
                    defaultExpanded={!showFindingsFirst}
                    {...sectionProps}
                >
                    <BrowserSettingsSection settings={preferenceSettings} />
                </DebugSection>
            )}
            {showDataGroup && (
                <DebugSection id="data" title={DATA_GROUP_TITLE} defaultExpanded={showFindingsFirst} {...sectionProps}>
                    {dataJsonSections.map((section) => (
                        <JsonSectionView key={section.title} section={section} idPrefix="json:" {...sectionProps} />
                    ))}
                    {showDataQuality && (
                        <DebugSection
                            id="data-quality"
                            title={DATA_QUALITY_TITLE}
                            defaultExpanded={showFindingsFirst}
                            {...sectionProps}
                        >
                            <DebugSection
                                id="data-quality/datasources"
                                title="Datasources"
                                defaultExpanded
                                {...sectionProps}
                            >
                                <DatasourceFindings />
                            </DebugSection>
                            {hasSpatialStores && (
                                <DebugSection
                                    id="data-quality/stores"
                                    title="SpatialData stores"
                                    defaultExpanded
                                    {...sectionProps}
                                >
                                    <SpatialStoresQuality />
                                </DebugSection>
                            )}
                            <DebugSection
                                id="data-quality/charts"
                                title="Chart configs"
                                defaultExpanded={findingsOnOpen.charts}
                                {...sectionProps}
                            >
                                <ChartFindingsSection validationFindings={validationFindings} />
                            </DebugSection>
                            {dataQualitySettings.map((setting) => (
                                <ChoiceSettingControl key={setting.key} setting={setting} />
                            ))}
                        </DebugSection>
                    )}
                </DebugSection>
            )}
            {showDebugGroup && (
                <DebugSection id="debug" title={DEBUG_GROUP_TITLE} {...sectionProps}>
                    {showReport && (
                        <DebugSection id="report" title="Report an issue or a bug" {...sectionProps}>
                            <Typography>
                                {DEBUG_JSON_REPORT_MESSAGE[0]}{" "}
                                <Link
                                    href={`mailto:${MDV_EMAIL}?subject=MDV%20Bug%20Report`}
                                    sx={{
                                        textDecoration: "none",
                                        "&.MuiLink-root": { color: "info.main" },
                                    }}
                                >
                                    {MDV_EMAIL}
                                </Link>
                            </Typography>
                            <Typography sx={{ mt: 1 }}>{DEBUG_JSON_REPORT_MESSAGE[1]}</Typography>
                            <Typography sx={{ mt: 1 }}>{DEBUG_JSON_REPORT_MESSAGE[2]}</Typography>
                        </DebugSection>
                    )}
                    {showFaultInjection && (
                        <DebugSection id="fault-injection" title="Fault Injection" {...sectionProps}>
                            <Typography sx={{ mb: 1 }}>
                                Select a one-shot fault to apply to the next <code>/get_data</code> request. The project
                                reloads automatically.
                            </Typography>
                            <Box sx={{ display: "flex", flexWrap: "wrap", gap: 1 }}>
                                <CustomTooltip tooltipText="The frontend discards one loaded column batch and returns no data.">
                                    <Button
                                        variant="outlined"
                                        size="small"
                                        onClick={() => injectFaultAndReload("empty")}
                                    >
                                        Return empty data
                                    </Button>
                                </CustomTooltip>
                                <CustomTooltip tooltipText="The frontend replaces one response body with invalid bytes.">
                                    <Button
                                        variant="outlined"
                                        size="small"
                                        onClick={() => injectFaultAndReload("corrupt")}
                                    >
                                        Corrupt data
                                    </Button>
                                </CustomTooltip>
                                <CustomTooltip tooltipText="Client-side one-shot delay, then failure.">
                                    <Button
                                        variant="outlined"
                                        size="small"
                                        onClick={() => injectFaultAndReload("timeout")}
                                    >
                                        Timeout
                                    </Button>
                                </CustomTooltip>
                            </Box>
                        </DebugSection>
                    )}
                    {showTechnicalBrowserSettings && (
                        <DebugSection
                            id="technical-browser-settings"
                            title={TECHNICAL_SETTINGS_TITLE}
                            {...sectionProps}
                        >
                            <BrowserSettingsSection
                                settings={technicalBrowserSettings}
                                intro="For diagnosing, testing and developing MDV. Like Preferences, these apply to every project opened in this browser."
                            />
                        </DebugSection>
                    )}
                    {debugJsonSections.map((section) => (
                        <JsonSectionView key={section.title} section={section} idPrefix="json:" {...sectionProps} />
                    ))}
                </DebugSection>
            )}
        </div>
    );
});

export default DebugJsonDialogComponent;
