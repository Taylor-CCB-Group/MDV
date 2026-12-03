import { useVirtualizer } from "@tanstack/react-virtual";
import { observer } from "mobx-react-lite";
import {
    type CSSProperties,
    type KeyboardEvent,
    type MouseEvent,
    memo,
    useCallback,
    useEffect,
    useId,
    useLayoutEffect,
    useMemo,
    useRef,
    useState,
} from "react";
import type BaseChart from "@/charts/BaseChart";
import type { DataColumn } from "@/charts/charts";
import { getProjectURL } from "@/dataloaders/DataLoaderUtil";
import { sortOrder } from "@/datastore/sortColumns";
import { type FieldSpec, flattenFields, isColumnLoaded } from "@/lib/columnTypeHelpers";
import { useChart, useDataStore } from "../../context";
import { useFieldSpec, useFilteredIndices } from "../../hooks";
import { useHighlightedIndices, useHighlightRows } from "../../selectionHooks";
import type { ImageTableChartState, ImageTableConfig } from "./imageTableConfig";
import {
    computeTileLayout,
    firstVisiblePosition,
    type ImageSetMetadata,
    type ImageSize,
    imageBaseUrl,
    imageUrl,
    resolveAspectRatio,
    resolveImageSource,
    resolvePreferredWidth,
    scrollTopForPosition,
} from "./imageTableLayout";
import { moveTilePosition, positionOfRow, selectByKeyboard, selectTile } from "./imageTableSelection";

const SELECTED_BORDER = "4px solid goldenrod";

let nextListenerId = 0;

function columnValue(column: DataColumn<any> | undefined, row: number) {
    if (!column || !isColumnLoaded(column)) return undefined;
    return column.getValue(row);
}

/**
 * The loaded column that `spec` names now, or undefined while it loads. `useFieldSpec` keeps
 * returning the previous column until a new one has loaded, which would sort or label by the
 * old column in the meantime. Reading the spec's fields here also follows linked columns.
 */
function useCurrentColumn(spec: FieldSpec | null | undefined) {
    const column = useFieldSpec(spec ?? undefined);
    const field = spec ? flattenFields(spec)[0] : undefined;
    return column && column.field === field ? column : undefined;
}

/** Filtered rows in display order: sorted by `sortBy` when it is set and loaded. */
function useDisplayOrder(sortColumn: DataColumn<any> | undefined, ascending: boolean) {
    const filtered = useFilteredIndices();
    return useMemo(() => {
        if (!sortColumn || !isColumnLoaded(sortColumn)) return filtered;
        const order = new Uint32Array(filtered);
        sortOrder(order, [
            {
                datatype: sortColumn.datatype,
                // `data` views the whole of the column's buffer
                buffer: sortColumn.data.buffer,
                values: sortColumn.values,
                stringLength: sortColumn.stringLength,
                desc: !ascending,
            },
        ]);
        return order;
    }, [filtered, sortColumn, ascending]);
}

/** Width of an element's content box, following resizes. */
function useContentWidth(ref: React.RefObject<HTMLElement | null>) {
    const [width, setWidth] = useState(0);
    useLayoutEffect(() => {
        const el = ref.current;
        if (!el) return;
        setWidth(el.clientWidth);
        // clientWidth excludes the scrollbar, which contentRect would include in some browsers
        const observer = new ResizeObserver(() => setWidth(el.clientWidth));
        observer.observe(el);
        return () => observer.disconnect();
    }, [ref]);
    return width;
}

type TileProps = {
    id: string;
    row: number;
    position: number;
    src: string;
    title: string;
    label?: string;
    style: CSSProperties;
    imageWidth: number;
    imageHeight: number;
    labelSize: number;
    selected: boolean;
    border?: string;
    overlayColor?: string;
    overlayOpacity: number;
    missing: boolean;
    onClick: (position: number, e: MouseEvent) => void;
    onMeasure?: (size: ImageSize) => void;
};

const ImageTile = memo(function ImageTile(props: TileProps) {
    const { imageWidth, imageHeight, labelSize } = props;
    const [failed, setFailed] = useState(false);
    // a tile is reused for another row as the grid scrolls
    // biome-ignore lint/correctness/useExhaustiveDependencies: reset when the image changes
    useEffect(() => setFailed(false), [props.src]);
    const imageStyle: CSSProperties = {
        width: imageWidth,
        height: imageHeight,
        border: props.border,
        boxSizing: "border-box",
        display: "block",
    };
    return (
        <div
            className="absolute cursor-pointer outline-none"
            style={props.style}
            id={props.id}
            role="option"
            tabIndex={-1}
            aria-selected={props.selected}
            data-row={props.row}
            onClick={(e) => props.onClick(props.position, e)}
            title={props.title}
        >
            {props.label !== undefined && (
                <div
                    className="mdv-image-label overflow-hidden whitespace-nowrap text-ellipsis"
                    style={{
                        width: imageWidth,
                        fontSize: labelSize,
                        lineHeight: `${labelSize}px`,
                        top: -labelSize - 2,
                    }}
                >
                    {props.label}
                </div>
            )}
            {failed ? (
                <div
                    className="text-xs opacity-60"
                    style={{
                        ...imageStyle,
                        display: "flex",
                        alignItems: "center",
                        justifyContent: "center",
                        outline: "1px dashed rgba(128, 128, 128, 0.6)",
                        outlineOffset: -1,
                    }}
                    role="img"
                    aria-label={props.title}
                >
                    no image
                </div>
            ) : (
                <img
                    src={props.src}
                    alt={props.title}
                    crossOrigin="anonymous"
                    draggable={false}
                    className={props.missing ? "mlv-tile-missing" : undefined}
                    style={imageStyle}
                    onLoad={(e) => {
                        const img = e.currentTarget;
                        props.onMeasure?.({ width: img.naturalWidth, height: img.naturalHeight });
                    }}
                    onError={() => setFailed(true)}
                />
            )}
            {props.overlayColor && props.overlayOpacity > 0 && (
                <div
                    className="absolute inset-0 pointer-events-none"
                    style={{ backgroundColor: props.overlayColor, opacity: props.overlayOpacity }}
                />
            )}
        </div>
    );
});

/**
 * A scrolling grid of one image per row, such as ROI thumbnails. Rows are the datasource's
 * filtered rows, optionally sorted; only the grid rows in view are in the DOM.
 */
export const ImageTableComponent = observer(function ImageTableComponent() {
    const chart = useChart<ImageTableConfig, BaseChart<ImageTableConfig> & ImageTableChartState>();
    const config = chart.config;
    const dataStore = useDataStore();

    // columns are loaded here as the config names them, linked columns included; the chart's
    // setters only write the config
    const keyColumn = useCurrentColumn(config.param?.[0]);
    const labelColumn = useCurrentColumn(config.image_label);
    const titleColumn = useCurrentColumn(config.image_title);
    const sortColumn = useCurrentColumn(config.sortBy);
    const order = useDisplayOrder(sortColumn, config.sortOrder ?? true);

    const source = resolveImageSource(config, dataStore.images as Record<string, ImageSetMetadata> | undefined);
    const rawBaseUrl = source?.baseUrl;
    const baseUrl = useMemo(() => (rawBaseUrl ? imageBaseUrl(rawBaseUrl, getProjectURL) : null), [rawBaseUrl]);

    // ---- layout ----
    const scrollRef = useRef<HTMLDivElement>(null);
    const containerWidth = useContentWidth(scrollRef);
    const [measured, setMeasured] = useState<ImageSize | null>(null);
    const onMeasure = useCallback(
        (size: ImageSize) => {
            if (size.width > 0 && size.height > 0) {
                chart.naturalSize = size;
                setMeasured((m) => m ?? size);
            }
        },
        [chart],
    );
    const layout = computeTileLayout({
        containerWidth,
        preferredWidth: resolvePreferredWidth(config.image_width, measured),
        aspectRatio: resolveAspectRatio(config.image_aspect_ratio, measured),
        margins: config.margins,
        hasLabel: !!config.image_label,
    });
    const { columns, rowHeight } = layout;
    const gridRows = Math.ceil(order.length / columns);

    const virtualizer = useVirtualizer({
        count: gridRows,
        getScrollElement: () => scrollRef.current,
        estimateSize: () => rowHeight,
        overscan: 3,
        paddingEnd: config.margins?.top_bottom ?? 10,
    });

    // keep the first tile in view when the tiles change size or the number per row changes
    const lastLayout = useRef({ columns, rowHeight });
    useLayoutEffect(() => {
        const prev = lastLayout.current;
        lastLayout.current = { columns, rowHeight };
        if (prev.columns === columns && prev.rowHeight === rowHeight) return;
        const el = scrollRef.current;
        const first = el ? firstVisiblePosition(el.scrollTop, prev.rowHeight, prev.columns) : 0;
        virtualizer.measure();
        if (el) el.scrollTop = scrollTopForPosition(first, rowHeight, columns);
    }, [columns, rowHeight, virtualizer]);

    // ---- selection ----
    const highlighted = useHighlightedIndices();
    const highlightedSet = useMemo(() => new Set(highlighted), [highlighted]);
    const highlightRows = useHighlightRows();
    const anchorRef = useRef<number | null>(null);
    // the tile the keyboard moves from, which the listbox reports to screen readers
    const [activeRow, setActiveRow] = useState<number | null>(null);
    const tileIdPrefix = useId();
    const tileId = (row: number) => `${tileIdPrefix}-row-${row}`;

    const scrollToPosition = useCallback(
        (position: number) => {
            if (position >= 0) virtualizer.scrollToIndex(Math.floor(position / columns), { align: "auto" });
        },
        [virtualizer, columns],
    );

    const onTileClick = useCallback(
        (position: number, e: MouseEvent) => {
            const next = selectTile({ order, position, anchor: anchorRef.current, current: highlighted, modifiers: e });
            if (!next) return;
            anchorRef.current = next.anchor;
            setActiveRow(order[position]);
            highlightRows(next.rows);
        },
        [order, highlighted, highlightRows],
    );

    const onKeyDown = useCallback(
        (e: KeyboardEvent) => {
            const found = positionOfRow(order, activeRow ?? anchorRef.current ?? highlighted[0]);
            const current = found === -1 ? null : found;
            const position = moveTilePosition(current, e.key, columns, order.length);
            if (position === null) return;
            e.preventDefault();
            const next = selectByKeyboard({
                order,
                position,
                anchor: anchorRef.current,
                from: current,
                shiftKey: e.shiftKey,
            });
            anchorRef.current = next.anchor;
            setActiveRow(order[position]);
            highlightRows(next.rows);
            scrollToPosition(position);
        },
        [order, columns, activeRow, highlighted, highlightRows, scrollToPosition],
    );

    // follow highlights made elsewhere (another chart, the table) to the first one shown here
    const orderRef = useRef(order);
    orderRef.current = order;
    const scrollToPositionRef = useRef(scrollToPosition);
    scrollToPositionRef.current = scrollToPosition;
    const [listenerKey] = useState(() => `image-table-${nextListenerId++}`);
    useEffect(() => {
        const listener = (type: string, data: { indexes: number[]; source?: unknown }) => {
            if (type !== "data_highlighted" || data.source === chart) return;
            const rows = new Set(data.indexes);
            const currentOrder = orderRef.current;
            for (let i = 0; i < currentOrder.length; i++) {
                if (rows.has(currentOrder[i])) {
                    anchorRef.current = currentOrder[i];
                    setActiveRow(currentOrder[i]);
                    scrollToPositionRef.current(i);
                    return;
                }
            }
        };
        dataStore.addListener(listenerKey, listener);
        return () => dataStore.removeListener(listenerKey);
    }, [dataStore, chart, listenerKey]);

    // ---- render ----
    if (!source || !baseUrl) {
        return (
            <div className="p-4 text-sm opacity-70">
                No images found: the chart names no image set in this datasource, and no image url.
            </div>
        );
    }
    const colorBy = chart.colorBy;
    const overlayOpacity = config.color_overlay ?? 0;
    const keyName = keyColumn?.name ?? "";
    const virtualRows = virtualizer.getVirtualItems();
    // only name the active tile while it is rendered: rows out of view aren't in the DOM
    const activePosition = positionOfRow(order, activeRow);
    const activeRendered =
        activePosition !== -1 && virtualRows.some((r) => r.index === Math.floor(activePosition / columns));

    return (
        <div
            ref={scrollRef}
            className="w-full h-full overflow-auto outline-none"
            style={{ imageRendering: config.pixelated ? "pixelated" : "auto" }}
            role="listbox"
            aria-multiselectable
            aria-label="Images"
            // focusable, so the arrow keys move the selection
            tabIndex={0}
            aria-activedescendant={activeRendered && activeRow !== null ? tileId(activeRow) : undefined}
            onKeyDown={onKeyDown}
        >
            <div className="relative w-full" style={{ height: virtualizer.getTotalSize() }}>
                {virtualRows.map((gridRow) => {
                    const start = gridRow.index * columns;
                    const end = Math.min(order.length, start + columns);
                    const tiles = [];
                    for (let position = start; position < end; position++) {
                        const row = order[position];
                        const key = columnValue(keyColumn, row);
                        const titleValue = columnValue(titleColumn, row);
                        const rgb = colorBy?.(row);
                        const color = rgb ? `rgb(${rgb[0]},${rgb[1]},${rgb[2]})` : undefined;
                        const selected = highlightedSet.has(row);
                        tiles.push(
                            <ImageTile
                                key={position - start}
                                id={tileId(row)}
                                row={row}
                                position={position}
                                src={imageUrl(baseUrl, key, source.type)}
                                title={
                                    titleColumn
                                        ? `${titleColumn.name}: ${titleValue}`
                                        : keyName
                                          ? `${keyName}: ${key}`
                                          : String(key)
                                }
                                label={labelColumn ? String(columnValue(labelColumn, row) ?? "") : undefined}
                                style={{
                                    left: layout.leftMargin + (position - start) * layout.columnPitch,
                                    top: gridRow.start + layout.topMargin,
                                }}
                                imageWidth={layout.imageWidth}
                                imageHeight={layout.imageHeight}
                                labelSize={layout.labelSize}
                                selected={selected}
                                border={selected ? SELECTED_BORDER : color ? `4px solid ${color}` : undefined}
                                overlayColor={color}
                                overlayOpacity={overlayOpacity}
                                missing={key === "missing"}
                                onClick={onTileClick}
                                onMeasure={measured ? undefined : onMeasure}
                            />,
                        );
                    }
                    return <div key={gridRow.key}>{tiles}</div>;
                })}
            </div>
        </div>
    );
});
