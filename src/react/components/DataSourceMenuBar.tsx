import { observer } from "mobx-react-lite";
import { type MouseEvent, useCallback, useEffect, useMemo, useState, useSyncExternalStore } from "react";
import type BaseChart from "@/charts/BaseChart";
import type { BaseConfig } from "@/charts/BaseChart";
import type { DataSource } from "@/charts/charts";
import AddChartDialogReact from "@/charts/dialogs/AddChartDialogReact";
import { AnnotationDialogReact } from "@/charts/dialogs/AnnotationDialogReact";
import ColorPaletteWrapper from "@/charts/dialogs/ColorPaletteWrapper";
import RenameDatasourceDialog from "@/charts/dialogs/RenameDatasourceDialog";
import { isPatchGridDataSource, PatchGridDialog } from "@/computed/ui/PatchGridDialog";
import { canMakePatchGrid } from "@/computed/ui/patchGridControls";
import type DataStore from "@/datastore/DataStore";
import { getDataSourceDisplayName } from "@/datastore/dataSourceDisplayName";
import { ContextMenu } from "@/utilities/ContextMenu";
import { useChartManager } from "../hooks";
import { findMultiLineMerges } from "./multiline/multiLineMerge";
import "./DataSourceMenuBar.css";

/** microtip's tooltip attributes; it only shows a tooltip on an element with role="tooltip" */
function tooltipProps(text: string, size: "small" | "medium" = "small", position = "bottom-left") {
    return {
        role: "tooltip",
        "aria-label": text,
        "data-microtip-size": size,
        "data-microtip-position": position,
    } as const;
}

type MenuIconProps = {
    icon: string;
    tooltip: string;
    tooltipPosition?: string;
    size?: string;
    onClick: (event: MouseEvent<HTMLSpanElement>) => void;
};

/**
 * The same markup as `createMenuIcon` in `utilities/Elements.js`, so these icons take the
 * legacy `.ciview-menu-icon` and microtip styles and sit alongside the ones that
 * `ChartManager.addMenuIcon` still appends to the bar.
 */
const MenuIcon = ({ icon, tooltip, tooltipPosition = "bottom-right", size = "18px", onClick }: MenuIconProps) => (
    <span
        role="tooltip"
        aria-label={tooltip}
        data-microtip-size="small"
        data-microtip-position={tooltipPosition}
        onClick={onClick}
    >
        <i className={`ciview-menu-icon ${icon}`} style={{ fontSize: size }} />
    </span>
);

let nextListenerId = 0;

/** The number of rows passing the datastore's filters, kept current as filters change. */
function useFilterSize(dataStore: DataStore) {
    const subscribe = useCallback(
        (onChange: () => void) => {
            const listenerId = `datasource-menu-bar-${nextListenerId++}`;
            dataStore.addListener(listenerId, (type: string) => {
                if (type === "filtered") onChange();
            });
            return () => dataStore.removeListener(listenerId);
        },
        [dataStore],
    );
    return useSyncExternalStore(subscribe, () => dataStore.filterSize);
}

type ChartManager = ReturnType<typeof useChartManager>;

/** A number that changes when a view loads or a chart is added or removed, for re-reading the charts. */
function useChartsVersion(cm: ChartManager) {
    const [version, setVersion] = useState(0);
    useEffect(() => {
        const listenerId = `datasource-menu-bar-charts-${nextListenerId++}`;
        cm.addListener(listenerId, (type: string) => {
            if (type === "view_loaded" || type === "chart_added" || type === "chart_removed") setVersion((v) => v + 1);
        });
        return () => cm.removeListener(listenerId);
    }, [cm]);
    return version;
}

/**
 * Offers to merge multi-line charts that could be one grid chart (one per marker, say), when the
 * datasource has some: a menu with an entry per group. Never done unasked. An observer, so a
 * settings change that makes charts mergeable (or not) shows here.
 */
const MergeMultiLineChartsIcon = observer(({ dataSource }: { dataSource: DataSource }) => {
    const cm = useChartManager();
    const { name, dataStore } = dataSource;
    useChartsVersion(cm);
    // the charts' configs as they are now; positions are read when the menu opens
    const groups = findMultiLineMerges(cm.getAllCharts(name).map((chart: BaseChart<BaseConfig>) => chart.config)).map(
        (merge) => merge.charts.length,
    );
    const menu = useMemo(
        () =>
            new ContextMenu(() =>
                cm.viewManager.findMultiLineMerges(name).map((merge) => {
                    const categories = merge.config.categories ?? "";
                    const label = dataStore.getColumnName(categories) ?? categories;
                    return {
                        text: `Merge ${merge.charts.length} charts by ${label} into one grid chart`,
                        func: () => cm.viewManager.mergeMultiLineCharts(name, merge),
                    };
                }),
            ),
        [cm, name, dataStore],
    );
    if (groups.length === 0) return null;
    const tooltip =
        groups.length === 1
            ? `Merge ${groups[0]} multi-line charts into one`
            : `Merge multi-line charts (${groups.length} groups)`;
    return (
        <MenuIcon
            icon="fas fa-object-group"
            tooltip={tooltip}
            tooltipPosition="bottom"
            onClick={(e) => menu.show(e.nativeEvent)}
        />
    );
});

function subscribeToFullscreen(onChange: () => void) {
    document.addEventListener("fullscreenchange", onChange);
    return () => document.removeEventListener("fullscreenchange", onChange);
}

/** Whether `getElement()` is the element currently shown full screen. */
function useIsFullscreen(getElement: () => Element | null | undefined) {
    return useSyncExternalStore(subscribeToFullscreen, () => {
        const element = getElement();
        return !!element && document.fullscreenElement === element;
    });
}

/**
 * The bar above a datasource's charts: add chart, reset filters, colours, layout, tagging and
 * full screen on the left; the datasource's name (with a rename button when the project is
 * editable) and filtered row count on the right.
 *
 * `ChartManager._setUpMenu` mounts this inside `dataSource.menuBar`, each time a view is built.
 * An observer, because a derived datasource's store is replaced when a recompute changes its size.
 */
const DataSourceMenuBar = observer(({ dataSource }: { dataSource: DataSource }) => {
    const cm = useChartManager();
    const { name, dataStore } = dataSource;
    const displayName = getDataSourceDisplayName(dataStore);
    // a derived datasource is not on the server, so it cannot be renamed there
    const isEditable = cm.config.permission === "edit" && !dataSource.derived;
    const computed = cm.computed;
    const isPatchTable = !!dataSource.derived && !!computed && isPatchGridDataSource(computed, name);
    // a new patch table is a feature preview; an existing one can be edited either way
    const canMakePatches = !dataSource.derived && canMakePatchGrid(computed, [dataStore]);

    const size = dataStore.size;
    const filterSize = useFilterSize(dataStore);

    // the split pane holding this bar and the datasource's charts
    const getPane = useCallback(() => dataSource.menuBar?.parentElement, [dataSource]);
    const isFullscreen = useIsFullscreen(getPane);

    const handleColorSchemeClick = () => {
        try {
            new ColorPaletteWrapper(cm, dataSource);
        } catch (error) {
            console.error("error making ColorPalette", error);
            cm.createInfoAlert("Error making Color Palette", { type: "warning", duration: 2000 });
        }
    };

    const handleFullscreenClick = async () => {
        try {
            if (isFullscreen) {
                await document.exitFullscreen();
            } else {
                await getPane()?.requestFullscreen();
            }
        } catch (error) {
            console.error("fullscreen error caused: ", error);
        }
    };

    return (
        <>
            <MenuIcon icon="fas fa-chart-bar" tooltip="Add Chart" onClick={() => new AddChartDialogReact(dataStore)} />
            <MenuIcon icon="fas fa-sync-alt" tooltip="Reset All Filters" onClick={() => dataStore.removeAllFilters()} />
            <MenuIcon icon="fas fa-palette" tooltip="Change Color Scheme" onClick={handleColorSchemeClick} />
            <MenuIcon
                icon="fas fa-th"
                tooltip="Change layout"
                onClick={(e) => cm.layoutMenus[name].show(e.nativeEvent)}
            />
            <MenuIcon
                icon="fas fa-tags"
                tooltip="Tag Annotation"
                tooltipPosition="bottom"
                onClick={() => new AnnotationDialogReact(dataStore)}
            />
            {(isPatchTable || canMakePatches) && (
                <MenuIcon
                    icon="fas fa-border-all"
                    tooltip={isPatchTable ? "Edit patch grid" : "New patch table"}
                    tooltipPosition="bottom"
                    onClick={() => new PatchGridDialog(dataStore)}
                />
            )}
            <MergeMultiLineChartsIcon dataSource={dataSource} />
            <div className="mdv-ds-menu-info">
                <span className={isEditable ? "mdv-ds-name mdv-ds-name--editable" : "mdv-ds-name"}>
                    {/* the tooltip carries the full name, which is truncated when space is short */}
                    <span className="mdv-ds-name-tooltip" {...tooltipProps(displayName, "medium")}>
                        <span className="mdv-ds-name-text">{displayName}</span>
                    </span>
                    {isEditable && (
                        <span {...tooltipProps("Rename datasource")}>
                            <button
                                type="button"
                                className="mdv-ds-rename"
                                aria-label="Rename datasource"
                                onClick={() => new RenameDatasourceDialog(dataStore)}
                            >
                                <i className="fas fa-pen" aria-hidden="true" />
                            </button>
                        </span>
                    )}
                </span>
                <span {...tooltipProps(`${filterSize.toLocaleString()} of ${size.toLocaleString()} rows`)}>
                    <span className="mdv-ds-count">
                        {filterSize.toLocaleString()}
                        <span className="mdv-ds-count-track">
                            <span
                                className="mdv-ds-count-fill"
                                style={{ display: "block", width: `${size ? (filterSize / size) * 100 : 0}%` }}
                            />
                        </span>
                    </span>
                </span>
            </div>
            <MenuIcon
                icon={isFullscreen ? "fas fa-compress" : "fas fa-expand"}
                tooltip={isFullscreen ? "Exit Full Screen" : "Full Screen"}
                // it can sit at the bar's right edge, where a tooltip opening rightwards would widen the page
                tooltipPosition="bottom-left"
                onClick={handleFullscreenClick}
            />
        </>
    );
});

export default DataSourceMenuBar;
