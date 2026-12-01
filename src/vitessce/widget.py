import importlib.util
from urllib.parse import quote_plus
import json
import sys
import time
import uuid
import anywidget
from traitlets import Unicode, Dict, List, Int, Bool

from zarr.abc.store import RangeByteRequest, SuffixByteRequest
from zarr.core.buffer.core import default_buffer_prototype
from .sync_store import SyncStoreWrapper


MAX_PORT_TRIES = 1000
DEFAULT_PORT = 8000
DEFAULT_JS_PACKAGE_VERSION = '4.2.1'


class BackgroundServer:
    # Reference: https://github.com/gosling-lang/gos/blob/main/gosling/data/_background_server.py#L10
    def __init__(self, routes):
        from starlette.applications import Starlette
        from starlette.middleware import Middleware
        from starlette.middleware.cors import CORSMiddleware

        middleware = [
            Middleware(CORSMiddleware, allow_origins=[
                       '*'], allow_methods=["OPTIONS", "GET"], allow_headers=['Range'])
        ]
        self.app = Starlette(debug=True, routes=routes, middleware=middleware)
        self.port = None
        self.thread = None
        self.server = None

    def stop(self):
        if self.thread is None:
            return self
        assert self.server is not None
        try:
            self.server.should_exit = True
            # During interpreter shutdown, daemon threads are frozen and can
            # never finish, so joining them would hang forever
            # (e.g. when VitessceWidget.__del__ -> close() runs at exit).
            if not sys.is_finalizing():
                self.thread.join(timeout=5)
        finally:
            self.server = None
            self.thread = None
        return self

    def start(self, port=None, host=None, timeout=1, daemon=True, log_level="warning"):
        from uvicorn import Config, Server
        from threading import Thread

        if self.thread is not None:
            return self

        config = Config(
            app=self.app,
            port=port,
            host=(host if host is not None else "127.0.0.1"),
            timeout_keep_alive=timeout,
            log_level=log_level
        )
        self.port = config.port
        self.server = Server(config=config)
        self.thread = Thread(target=self.server.run, daemon=daemon)
        self.thread.start()

        while not self.server.started:
            time.sleep(1e-3)

        return self


class VitessceDataServer:
    def __init__(self):
        self.served_configs = []

    def stop_all(self):
        for config in self.served_configs:
            config.stop_all_servers()
        self.served_configs = []

    def register(self, config):
        if config not in self.served_configs:
            self.served_configs.append(config)


# Create a singleton to have a global way to stop all servers
# attached to configs.
data_server = VitessceDataServer()


def is_port_in_use(port):
    import socket
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        return s.connect_ex(('localhost', port)) == 0


def get_base_url_and_port(port, next_port, proxy=False, base_url=None, host_name=None):
    if port is None:
        use_port = next_port
        next_port += 1
        port_tries = 1
        while is_port_in_use(use_port) and port_tries < MAX_PORT_TRIES:
            use_port = next_port
            next_port += 1
            port_tries += 1
    else:
        use_port = port

    if base_url is None:
        if proxy:
            is_in_workspaces = sys.executable.startswith('/hive')
            if importlib.util.find_spec('jupyter_server_proxy') is None and not is_in_workspaces:
                raise ValueError(
                    "To use the widget through a proxy, jupyter-server-proxy must be installed.")
            if host_name is None:
                base_url = f"proxy/{use_port}"
            else:
                base_url = f"{host_name}/proxy/{use_port}"
        else:
            base_url = f"http://localhost:{use_port}"

    return base_url, use_port, next_port


def serve_routes(config, routes, use_port, server_host):
    if not config.has_server(use_port) and len(routes) > 0:
        server = BackgroundServer(routes)
        config.register_server(use_port, server)
        data_server.register(config)
        server.start(port=use_port, host=server_host)


def launch_vitessce_io(config, theme='light', port=None, base_url=None, host_name=None, proxy=False, open=True, server_host=None):
    import webbrowser
    base_url, use_port, _ = get_base_url_and_port(
        port, DEFAULT_PORT, proxy=proxy, base_url=base_url, host_name=host_name)
    config_dict = config.to_dict(base_url=base_url)
    routes = config.get_routes()

    stores = config.get_stores(base_url=base_url)
    if len(stores) > 0:
        raise ValueError('One or more files in this configuration have been provided via Zarr store, which can only be loaded via the widget. Either use VitessceConfig.widget or VitessceConfig.display (instead of .web_app), or provide the files via _path or _url (rather than _store) parameters.')

    serve_routes(config, routes, use_port, server_host)
    vitessce_url = f"http://vitessce.io/#?theme={theme}&url=data:," + quote_plus(
        json.dumps(config_dict))
    if open:
        webbrowser.open(vitessce_url)
    return vitessce_url


def get_uid_str(uid):
    if uid is None or not str(uid).isalnum():
        uid_str = str(uuid.uuid4())[:4]
    else:
        uid_str = uid
    return uid_str


# lang: js
ESM = """
let importWithMap;
try {
    importWithMap = (await import('https://unpkg.com/dynamic-importmap@0.1.0')).importWithMap;
} catch(e) {
    console.warn("Import of dynamic-importmap failed, trying fallback.");
    importWithMap = (await import('https://cdn.vitessce.io/dynamic-importmap@0.1.0/dist/index.js')).importWithMap;
}

const successfulImportMap = {
    imports: {

    },
};
const importMap = {
  imports: {
    "react": "https://esm.sh/react@19.2.6?dev",
    // needed when using custom_js_url
    "react/jsx-runtime": "https://esm.sh/react@19.2.6/jsx-runtime?dev",
    "react-dom": "https://esm.sh/react-dom@19.2.6?dev",
    "react-dom/client": "https://esm.sh/react-dom@19.2.6/client?dev",
    // needed for three-based views which dynamically import their three-related dependencies.
    // The `external=` param makes esm.sh leave these as bare specifiers (resolved via this import map)
    // rather than bundling/resolving its own copies, which would result in
    // "Multiple instances of Three.js being imported" (and duplicate React/R3F instances).
    // Note: @pmndrs/pointer-events imports three without declaring it as a dependency,
    // so it must be externalized and mapped explicitly as well.
    "three": "https://esm.sh/three@0.162.0?dev",
    // Prefix mapping for subpath imports like "three/addons/loaders/GLTFLoader.js".
    // Uses esm.sh path-style query params since query strings cannot be appended to prefix mappings.
    "three/": "https://esm.sh/three@0.162.0&dev&external=three/",
    "@react-three/fiber": "https://esm.sh/@react-three/fiber@^9.0.0?dev&external=react,react-dom,three",
    "@react-three/drei": "https://esm.sh/@react-three/drei@^10.0.0?dev&external=react,react-dom,three,@react-three/fiber",
    "@react-three/xr": "https://esm.sh/@react-three/xr@^6.0.0?dev&external=react,react-dom,three,@react-three/fiber,@react-three/drei,@pmndrs/pointer-events",
    "@pmndrs/pointer-events": "https://esm.sh/@pmndrs/pointer-events@~6.6.32?dev&external=three"
  },
};
const fallbackImportMap = {
    imports: {
        "react": "https://cdn.vitessce.io/react@19.2.6/index.js",
        "react-dom": "https://cdn.vitessce.io/react-dom@19.2.6/index.js",
        "react-dom/client": "https://cdn.vitessce.io/react-dom@19.2.6/es2022/client.mjs",
        // needed when using custom_js_url
        "react/jsx-runtime": "https://esm.sh/react@19.2.6/jsx-runtime?dev",
        // Replaced with version-specific URL below.
        "vitessce": "https://cdn.vitessce.io/vitessce@VERSION/dist/index.min.js",
    },
};
/*
const fallbackDevImportMap = {
    imports: {
        "react": "https://cdn.vitessce.io/react@19.2.6/index_dev.js",
        "react-dom": "https://cdn.vitessce.io/react-dom@19.2.6/index_dev.js",
        "react-dom/client": "https://cdn.vitessce.io/react-dom@19.2.6/es2022/client.development.mjs",
        // Replaced with version-specific URL below.
        "vitessce": "https://cdn.vitessce.io/@vitessce/dev@VERSION/dist/index.js",
    },
};
*/

async function importWithMapAndFallback(moduleName, importMap, fallbackMap) {
    let result = null;
    if (!fallbackMap) {
        // fallbackMap is null, user may have provided custom JS URL.
        result = await importWithMap(moduleName, {
            imports: {
                ...importMap.imports,
                ...successfulImportMap.imports,
            },
        });
        successfulImportMap.imports[moduleName] = importMap.imports[moduleName];
    } else {
        try {
            result = await importWithMap(moduleName, {
                imports: {
                    ...importMap.imports,
                    ...successfulImportMap.imports,
                },
            });
            successfulImportMap.imports[moduleName] = importMap.imports[moduleName];
        } catch (e) {
            console.warn(`Importing ${moduleName} failed with importMap`, importMap, "trying fallback", fallbackMap, successfulImportMap);
            result = await importWithMap(moduleName, {
                imports: {
                    ...fallbackMap.imports,
                    ...successfulImportMap.imports,
                },
            });
            successfulImportMap.imports[moduleName] = fallbackMap.imports[moduleName];
        }
    }
    return result;
}


const React = await importWithMapAndFallback("react", importMap, fallbackImportMap);
const { createRoot } = await importWithMapAndFallback("react-dom/client", importMap, fallbackImportMap);

const e = React.createElement;

function isAbsoluteUrl(s) {
    return s?.startsWith('http://') || s?.startsWith('https://') || s?.startsWith('data:') || s?.startsWith('blob:') || s?.startsWith('file:') || s?.startsWith('//');
}
const WORKSPACES_URL_KEYWORD = 'https://workspaces-pt';
const OPTIONS_URL_KEYS = ['offsetsUrl', 'refSpecUrl'];
const prefersDark = window.matchMedia && window.matchMedia('(prefers-color-scheme: dark)').matches;
// The jupyter server may be running through a proxy,
// which means that the client needs to prepend the part of the URL before /proxy/8000 such as
// https://hub.gke2.mybinder.org/user/vitessce-vitessce-python-swi31vcv/proxy/8000/A/0/cells
// For workspaces: https://workspaces-pt.hubmapconsortium.org/passthrough/HOSTNAME/PORT/ADDITIONAL_PATH_INFO?QUERY_PARAMS=HELLO_WORLD
function prependBaseUrl(config, proxy, hasHostName) {
    if (!proxy || hasHostName) {
        return config;
    }
    const { origin, pathname } = new URL(window.location.href);
    const isInWorkspaces = origin.startsWith(WORKSPACES_URL_KEYWORD);
    const jupyterLabConfigEl = document.getElementById('jupyter-config-data');

    let baseUrl;
    if (isInWorkspaces) {
        const pathSegments = pathname.split('/');
        const passthroughIndex = pathSegments.indexOf('passthrough');
        if (passthroughIndex !== -1) {
            baseUrl = pathSegments.slice(0, passthroughIndex + 3).join('/');
            baseUrl += '/';
        }
    } else if (jupyterLabConfigEl) {
        // This is jupyter lab
        baseUrl = JSON.parse(jupyterLabConfigEl.textContent || '').baseUrl;
    } else {
        // This is jupyter notebook
        baseUrl = document.getElementsByTagName('body')[0].getAttribute('data-base-url');
    }
    return {
        ...config,
        datasets: config.datasets.map(d => ({
            ...d,
            files: d.files.map(f => {
                const updatedFileDef = { ...f };
                if (f.url && !isAbsoluteUrl(f.url) ) {
                    // Update the main file URL if necessary.
                    updatedFileDef.url = `${origin}${baseUrl}${f.url}`;
                }
                if (f.options) {
                    // Update any urls within the options object
                    const updatedOptions = { ...f.options };
                    OPTIONS_URL_KEYS.forEach(key => {
                        const optionValue = updatedOptions[key];
                        if (optionValue && !isAbsoluteUrl(optionValue)) {
                            updatedOptions[key] = `${origin}${baseUrl}${optionValue}`;
                        }
                    });

                    // Update image URLs if they exist
                    if ('images' in f.options && Array.isArray(f.options.images)) {
                        const updatedImages = f.options.images.map(image => {
                            const updatedImage = { ...image };

                            if (image.url && !isAbsoluteUrl(image.url)) {
                                updatedImage.url = `${origin}${baseUrl}${image.url}`;
                            }

                            const metadata = { ...image.metadata };
                            if (metadata?.omeTiffOffsetsUrl && !isAbsoluteUrl(metadata.omeTiffOffsetsUrl)) {
                                metadata.omeTiffOffsetsUrl = `${origin}${baseUrl}${metadata.omeTiffOffsetsUrl}`;
                            }

                            updatedImage.metadata = metadata;

                            return updatedImage;
                        });

                        updatedOptions.images = updatedImages;
                    }
                    updatedFileDef.options = updatedOptions;
                }
                return updatedFileDef;
            }),
        })),
    };
}

// Fallback UUID for non-secure (http://) contexts where crypto.randomUUID is unavailable.
// Reference: https://stackoverflow.com/a/8809472
function generateId() {
    let d = new Date().getTime(),
        d2 = ((typeof performance !== 'undefined') && performance.now && (performance.now() * 1000)) || 0;
  return 'xxxxxxxx-xxxx-4xxx-yxxx-xxxxxxxxxxxx'.replace(/[xy]/g, c => {
    let r = Math.random() * 16;
    if (d > 0) {
      r = (d + r) % 16 | 0;
      d = Math.floor(d / 16);
    } else {
      r = (d2 + r) % 16 | 0;
      d2 = Math.floor(d2 / 16);
    }
    return (c == 'x' ? r : (r & 0x3 | 0x8)).toString(16);
  });
}

// Custom invoke matching the anywidget-command protocol implemented on the Python side.
function invoke(model, name, msg, buffers, signal) {
    const id = generateId();
    const abortSignal = signal ?? AbortSignal.timeout(30000);
    return new Promise((resolve, reject) => {
        if (abortSignal.aborted) { reject(abortSignal.reason); return; }
        abortSignal.addEventListener("abort", () => {
            model.off("msg:custom", handler);
            reject(abortSignal.reason);
        });
        function handler(responseMsg, responseBuffers) {
            if (!responseMsg || responseMsg.id !== id) return;
            model.off("msg:custom", handler);
            resolve([responseMsg.response, responseBuffers]);
        }
        model.on("msg:custom", handler);
        model.send({ id, kind: "anywidget-command", name, msg }, undefined, buffers ?? []);
    });
}


async function render(view) {
    const cssUid = view.model.get('uid');
    const jsDevMode = view.model.get('js_dev_mode');
    const jsPackageVersion = view.model.get('js_package_version');
    const customJsUrl = view.model.get('custom_js_url');
    const pluginEsmArr = view.model.get('plugin_esm');
    const remountOnUidChange = view.model.get('remount_on_uid_change');
    const storeUrls = view.model.get('store_urls');
    const invokeTimeout = view.model.get('invoke_timeout');
    const invokeBatched = view.model.get('invoke_batched');
    const preventScroll = view.model.get('prevent_scroll');

    const pageMode = view.model.get('page_mode');
    const pageEsm = view.model.get('page_esm');

    const pkgName = (jsDevMode ? "@vitessce/dev" : "vitessce");

    const hasCustomJsUrl = customJsUrl.length > 0;

    importMap.imports["vitessce"] = (hasCustomJsUrl
        ? customJsUrl
        : `https://unpkg.com/${pkgName}@${jsPackageVersion}`
    );
    let fallbackImportMapToUse = null;
    if (!hasCustomJsUrl) {
        fallbackImportMapToUse = fallbackImportMap;
        if (jsDevMode) {
            fallbackImportMapToUse.imports["vitessce"] = `https://cdn.vitessce.io/vitessce@${jsPackageVersion}/dist/index.min.js`;
        } else {
            fallbackImportMapToUse.imports["vitessce"] = `https://cdn.vitessce.io/@vitessce/dev@${jsPackageVersion}/dist/index.js`;
        }
    }

    const {
        Vitessce,
        PluginFileType,
        PluginViewType,
        PluginCoordinationType,
        PluginJointFileType,
        PluginAsyncFunction,
        z,
        useCoordination,
        usePageModeView,
        useGridItemSize,
        // TODO: names and function signatures are subject to change for the following functions
        // Reference: https://github.com/keller-mark/use-coordination/issues/37#issuecomment-1946226827
        useComplexCoordination,
        useMultiCoordinationScopesNonNull,
        useMultiCoordinationScopesSecondaryNonNull,
        useComplexCoordinationSecondary,
        useCoordinationScopes,
        useCoordinationScopesBy,
    } = await importWithMapAndFallback("vitessce", importMap, fallbackImportMapToUse);

    let pluginViewTypes = [];
    let pluginCoordinationTypes = [];
    let pluginFileTypes = [];
    let pluginJointFileTypes = [];
    let pluginAsyncFunctions = [];

    let pending = [];
    let batchId = 0;

    async function processBatch(prevPendingArr) {
        const [dataArr, buffersArr] = await invoke(
            view.model,
            "_zarr_get_multi",
            prevPendingArr.map(d => d.params),
            null,
            AbortSignal.timeout(invokeTimeout),
        );
        prevPendingArr.forEach((prevPendingItem, i) => {
            const data = dataArr[i];
            const bufferData = buffersArr[i];
            const { params, resolve, reject } = prevPendingItem;
            const [storeUrl, key] = params;

            if (!data.success) {
                resolve(undefined);
                return;
            }

            if (ArrayBuffer.isView(bufferData)) {
                resolve(new Uint8Array(bufferData.buffer, bufferData.byteOffset, bufferData.byteLength));
                return;
            }
            resolve(new Uint8Array(bufferData.buffer));
            return;
        });
    }

    function run() {
        processBatch(pending);
        pending = [];
        batchId = 0;
    }

    function enqueue(params) {
        batchId = batchId || requestAnimationFrame(() => run());
        let { promise, resolve, reject } = Promise.withResolvers();
        pending.push({ params, resolve, reject });
        return promise;
    }


    const stores = Object.fromEntries(
        storeUrls.map(storeUrl => ([
            storeUrl,
            {
                async get(key) {
                    if (invokeBatched) {
                        return enqueue([storeUrl, key]);
                    } else {
                        // Do not submit zarr gets in batches. Instead, submit individually.
                        const [data, buffers] = await invoke(
                            view.model,
                            "_zarr_get",
                            [storeUrl, key],
                            null,
                            AbortSignal.timeout(invokeTimeout),
                        );
                        if (!data.success) return undefined;

                        if (ArrayBuffer.isView(buffers[0])) {
                            return new Uint8Array(buffers[0].buffer, buffers[0].byteOffset, buffers[0].byteLength);
                        }
                        return new Uint8Array(buffers[0].buffer);
                    }
                },
                async getRange(key, rangeQuery) {
                    if (invokeBatched) {
                        return enqueue([storeUrl, key, rangeQuery]);
                    } else {
                        // Do not submit zarr gets in batches. Instead, submit individually.
                        const [data, buffers] = await invoke(
                            view.model,
                            "_zarr_get_range",
                            [storeUrl, key, rangeQuery],
                            null,
                            AbortSignal.timeout(invokeTimeout),
                        );
                        if (!data.success) return undefined;

                        if (ArrayBuffer.isView(buffers[0])) {
                            return new Uint8Array(buffers[0].buffer, buffers[0].byteOffset, buffers[0].byteLength);
                        }
                        return new Uint8Array(buffers[0].buffer);
                    }
                },
            }
        ])),
    );

    function invokePluginCommand(commandName, commandParams, commandBuffers) {
        return invoke(
            view.model,
            "_plugin_command",
            [commandName, commandParams],
            commandBuffers ?? null,
            AbortSignal.timeout(invokeTimeout),
        );
    }

    for (const pluginEsm of pluginEsmArr) {
        try {
            const pluginEsmUrl = URL.createObjectURL(new Blob([pluginEsm], { type: "text/javascript" }));
            const pluginModule = (await import(pluginEsmUrl)).default;
            URL.revokeObjectURL(pluginEsmUrl);

            const pluginDeps = {
                React,
                PluginFileType,
                PluginViewType,
                PluginCoordinationType,
                PluginJointFileType,
                PluginAsyncFunction,
                z,
                invokeCommand: invokePluginCommand,
                useCoordination,
                useGridItemSize,
                useComplexCoordination,
                useMultiCoordinationScopesNonNull,
                useMultiCoordinationScopesSecondaryNonNull,
                useComplexCoordinationSecondary,
                useCoordinationScopes,
                useCoordinationScopesBy,
            };
            const pluginsObj = await pluginModule.createPlugins(pluginDeps);
            if(Array.isArray(pluginsObj.pluginViewTypes)) {
                pluginViewTypes = [...pluginViewTypes, ...pluginsObj.pluginViewTypes];
            }
            if(Array.isArray(pluginsObj.pluginCoordinationTypes)) {
                pluginCoordinationTypes = [...pluginCoordinationTypes, ...pluginsObj.pluginCoordinationTypes];
            }
            if(Array.isArray(pluginsObj.pluginFileTypes)) {
                pluginFileTypes = [...pluginFileTypes, ...pluginsObj.pluginFileTypes];
            }
            if(Array.isArray(pluginsObj.pluginJointFileTypes)) {
                pluginJointFileTypes = [...pluginJointFileTypes, ...pluginsObj.pluginJointFileTypes];
            }
            if(Array.isArray(pluginsObj.pluginAsyncFunctions)) {
                pluginAsyncFunctions = [...pluginAsyncFunctions, ...pluginsObj.pluginAsyncFunctions];
            }
        } catch(e) {
            console.error("Error loading plugin ESM or executing createPlugins function.");
            console.error(e);
        }
    }

    let PageComponent;
    if(pageMode && pageEsm.length > 0) {
        try {
            const pageEsmUrl = URL.createObjectURL(new Blob([pageEsm], { type: "text/javascript" }));
            const pageModule = (await import(pageEsmUrl)).default;
            URL.revokeObjectURL(pageEsmUrl);

            const pageDeps = {
                React,
                usePageModeView,
            };
            PageComponent = await pageModule.createPage(pageDeps);
        } catch(e) {
            console.error("Error loading page ESM or executing createPage function.")
            console.error(e);
        }
    }

    function VitessceWidget(props) {
        const { model, styleContainer } = props;

        const [config, setConfig] = React.useState(prependBaseUrl(model.get('_config'), model.get('proxy'), model.get('has_host_name')));
        const [validateConfig, setValidateConfig] = React.useState(true);
        const height = model.get('height');
        const theme = model.get('theme') === 'auto' ? (prefersDark ? 'dark' : 'light') : model.get('theme');

        const divRef = React.useRef();

        React.useEffect(() => {
            if(!divRef.current || !preventScroll) {
                return () => {};
            }

            function handleMouseEnter() {
                const jpn = divRef.current.closest('.jp-Notebook');
                if(jpn) {
                    jpn.style.overflow = "hidden";
                }
            }
            function handleMouseLeave(event) {
                if(event.relatedTarget === null || (event.relatedTarget && event.relatedTarget.closest('.jp-Notebook')?.length)) return;
                const jpn = divRef.current.closest('.jp-Notebook');
                if(jpn) {
                    jpn.style.overflow = "auto";
                }
            }
            divRef.current.addEventListener("mouseenter", handleMouseEnter);
            divRef.current.addEventListener("mouseleave", handleMouseLeave);

            return () => {
                if(divRef.current) {
                    divRef.current.removeEventListener("mouseenter", handleMouseEnter);
                    divRef.current.removeEventListener("mouseleave", handleMouseLeave);
                }
            };
        }, [divRef, preventScroll]);

        // Config changed on JS side (from within <Vitessce/>),
        // send updated config to Python side.
        const onConfigChange = React.useCallback((config) => {
            model.set('_config', config);
            setValidateConfig(false);
            model.save_changes();
        }, [model]);

        // Config changed on Python side,
        // pass to <Vitessce/> component to it is updated on JS side.
        React.useEffect(() => {
            model.on('change:_config', () => {
                const newConfig = prependBaseUrl(model.get('_config'), model.get('proxy'), model.get('has_host_name'));

                // Force a re-render and re-validation by setting a new config.uid value.
                // TODO: make this conditional on a parameter from Python.
                //newConfig.uid = `random-${Math.random()}`;
                //console.log('newConfig', newConfig);
                setConfig(newConfig);
            });
        }, []);

        const vitessceProps = {
            height, theme, config, onConfigChange, validateConfig,
            pluginViewTypes, pluginCoordinationTypes,
            pluginFileTypes,pluginJointFileTypes, pluginAsyncFunctions,
            remountOnUidChange, stores, pageMode, styleContainer,
        };

        return e('div', { ref: divRef, style: { height: height + 'px' } },
            e(React.Suspense, { fallback: e('div', {}, 'Loading...') },
                    e(Vitessce, vitessceProps,
                        (pageMode ? e(PageComponent, {}) : null)
                    ),
                ),
        );
    }

    const root = createRoot(view.el);
    // Marimo puts AnyWidgets in a Shadow Root, so we need to tell Emotion to
    // insert styles within the Shadow DOM.
    const rootNode = view.el.getRootNode();
    const styleContainer = rootNode === document ? undefined : rootNode;
    root.render(e(VitessceWidget, { model: view.model, styleContainer }));

    return () => {
        // Re-enable scrolling.
        const jpn = view.el.closest('.jp-Notebook');
        if(jpn) {
            jpn.style.overflow = "auto";
        }

        // Clean up React and DOM state.
        root.unmount();
        if(view._isFromDisplay) {
            view.el.remove();
        }
    };
}
export default { render };
"""

# lang: js
DEFAULT_PLUGIN_ESM = """
function createPlugins(utilsForPlugins) {
    const {
        React,
        PluginFileType,
        PluginViewType,
        PluginCoordinationType,
        PluginJointFileType,
        PluginAsyncFunction,
        z,
        useCoordination,
        invokeCommand,
    } = utilsForPlugins;
    return {
        pluginViewTypes: undefined,
        pluginFileTypes: undefined,
        pluginCoordinationTypes: undefined,
        pluginJointFileTypes: undefined,
        pluginAsyncFunctions: undefined,
    };
}
export default { createPlugins };
"""

# lang: js
DEFAULT_PAGE_ESM = """
function createPage(utilsForPage) {
    const {
        React,
        usePageModeView,
    } = utilsForPage;

    function PageComponent(props) {
        const BiomarkerSelect = usePageModeView('biomarker-select');

        return (
            <div>
                <BiomarkerSelect />
            </div>
        );
    }
    return PageComponent;
}
export default { createPage };
"""


class VitesscePlugin:
    """
    A class that represents a Vitessce widget plugin. Custom plugins can be created by subclassing this class.
    """

    #: The ES module string for the plugin.
    plugin_esm = DEFAULT_PLUGIN_ESM  # type: str

    #: A dictionary mapping command name strings to functions. Functions should take two arguments (message, buffers) and return a tuple (response, buffers).
    commands = {}  # type: dict

    def on_config_change(self, new_config):
        """
        Config change handler.

        :param dict new_config: The new config object.

        :returns: config (likely with new "uid" property) or None
        :rtype: dict or None
        """
        raise NotImplementedError("on_config_change may optionally be implemented by subclasses.")


class VitessceWidget(anywidget.AnyWidget):
    """
    A class to represent a Jupyter widget for Vitessce. Not intended to be instantiated directly; instead, use ``VitessceConfig.widget``.

    .. code-block:: python
        :emphasize-lines: 4

        from vitessce import VitessceConfig

        vc = VitessceConfig.from_object(my_scanpy_object)
        vw = vc.widget()
        vw
    """
    _esm = ESM

    # Widget specific property.
    # Widget properties are defined as traitlets. Any property tagged with `sync=True`
    # is automatically synced to the frontend *any* time it changes in Python.
    # It is synced back to Python from the frontend *any* time the model is touched.

    #: Dictionary representation of the Vitessce JSON configuration. Synced via traitlets upon interactions.
    _config = Dict({}).tag(sync=True)  # type: dict

    #: The VitessceConfig instance used to create this widget. Not synced upon interactions.
    config = None  # type: vitessce.config.VitessceConfig

    height = Int(600).tag(sync=True)
    theme = Unicode('auto').tag(sync=True)
    proxy = Bool(False).tag(sync=True)
    uid = Unicode('').tag(sync=True)
    has_host_name = Bool(False).tag(sync=True)

    next_port = DEFAULT_PORT

    js_package_version = Unicode(DEFAULT_JS_PACKAGE_VERSION).tag(sync=True)
    js_dev_mode = Bool(False).tag(sync=True)
    custom_js_url = Unicode('').tag(sync=True)
    plugin_esm = List(trait=Unicode(''), default_value=[]).tag(sync=True)
    remount_on_uid_change = Bool(True).tag(sync=True)
    page_mode = Bool(False).tag(sync=True)
    page_esm = Unicode('').tag(sync=True)
    invoke_timeout = Int(300000).tag(sync=True)
    invoke_batched = Bool(True).tag(sync=True)
    prevent_scroll = Bool(True).tag(sync=True)

    store_urls = List(trait=Unicode(''), default_value=[]).tag(sync=True)

    def __init__(self, config, height=600, theme='auto', uid=None, port=None, proxy=False, js_package_version=DEFAULT_JS_PACKAGE_VERSION, js_dev_mode=False, custom_js_url='', plugins=None, remount_on_uid_change=True, prefer_local=True, invoke_timeout=300000, invoke_batched=True, page_mode=False, page_esm=None, prevent_scroll=True, server_host=None):
        """
        Construct a new Vitessce widget. Not intended to be instantiated directly; instead, use ``VitessceConfig.widget``.

        :param config: A view config instance.
        :type config: VitessceConfig
        :param str theme: The theme name, either "light" or "dark". By default, "auto", which selects light or dark based on operating system preferences.
        :param int height: The height of the widget, in pixels. By default, 600.
        :param int port: The port to use when serving data objects on localhost. By default, 8000.
        :param bool proxy: Is this widget being served through a proxy, for example with a cloud notebook (e.g. Binder)?
        :param str js_package_version: The version of the NPM package ('vitessce' if not js_dev_mode else '@vitessce/dev').
        :param bool js_dev_mode: Should @vitessce/dev be used (typically for debugging purposes)? By default, False.
        :param str custom_js_url: A URL to a JavaScript file to use (instead of 'vitessce' or '@vitessce/dev' NPM package).
        :param list[VitesscePlugin] plugins: A list of subclasses of VitesscePlugin. Optional.
        :param bool remount_on_uid_change: Passed to the remountOnUidChange prop of the <Vitessce/> React component. By default, True.
        :param bool prefer_local: Should local data be preferred (only applies to `*_artifact` data objects)? By default, True.
        :param int invoke_timeout: The timeout in milliseconds for invoking Python functions from JavaScript. By default, 300000.
        :param bool invoke_batched: Should invocations (Zarr gets) be submitted in batch, or individually? By default, True.
        :param bool page_mode: Whether to render the <Vitessce/> component in grid-mode or page-mode. By default, False.
        :param str page_esm: The ES module string for the page component creation function. Optional.
        :param bool prevent_scroll: Should mouseover in the Vitessce widget prevent disable the scrolling of the notebook? By default, True.
        :param str server_host: The host to which the Uvicorn server should bind. Specify "0.0.0.0" to bind to all interfaces. By default, "127.0.0.1".

        Note: these parameter docstrings need to be manually kept in sync with the VitessceConfig.widget docstring.
        """

        base_url, use_port, VitessceWidget.next_port = get_base_url_and_port(
            port, VitessceWidget.next_port, proxy=proxy)
        # Note:
        # - self.config is the VitessceConfig instance.
        # - self._config is the JSON configuration, synced via traitlets

        self.config = config
        self.port = use_port
        config_dict = config.to_dict(base_url=base_url)
        routes = config.get_routes()

        self._stores = config.get_stores(base_url=base_url, prefer_local=prefer_local)
        self._plugins = plugins or []

        plugin_esm = [p.plugin_esm for p in self._plugins]
        self._plugin_commands = {}
        for plugin in self._plugins:
            self._plugin_commands.update(plugin.commands)

        uid_str = get_uid_str(uid)

        super(VitessceWidget, self).__init__(
            _config=config_dict, height=height, theme=theme, proxy=proxy,
            js_package_version=js_package_version, js_dev_mode=js_dev_mode, custom_js_url=custom_js_url,
            plugin_esm=plugin_esm, remount_on_uid_change=remount_on_uid_change,
            page_mode=page_mode, page_esm=('' if page_esm is None else page_esm),
            invoke_timeout=invoke_timeout, invoke_batched=invoke_batched, prevent_scroll=prevent_scroll,
            uid=uid_str, store_urls=list(self._stores.keys())
        )

        # Register chained plugin on_config_change functions with a change observer.
        def handle_config_change(change):
            new_config = change.new
            for plugin in self._plugins:
                try:
                    new_config = plugin.on_config_change(new_config)
                except NotImplementedError:
                    # It is optional for plugins to implement on_config_change.
                    pass
            if new_config is not None:
                self._config = new_config

        self.observe(handle_config_change, names=['_config'])

        serve_routes(config, routes, use_port, server_host)

        # Set up custom ipywidgets message handlers for invoking commands RPC-style.
        self.on_msg(self._handle_msg)

    def _get_coordination_value(self, coordination_type, coordination_scope):
        obj = self._config['coordinationSpace'][coordination_type]
        obj_scopes = list(obj.keys())
        if coordination_scope is not None:
            if coordination_scope in obj_scopes:
                return obj[coordination_scope]
            else:
                raise ValueError(
                    f"The specified coordination scope '{coordination_scope}' could not be found for the coordination type '{coordination_type}'. Known coordination scopes are {obj_scopes}")
        else:
            if len(obj_scopes) == 1:
                auto_coordination_scope = obj_scopes[0]
                return obj[auto_coordination_scope]
            elif len(obj_scopes) > 1:
                raise ValueError(
                    f"The coordination scope could not be automatically determined because multiple coordination scopes exist for the coordination type '{coordination_type}'. Please specify one of {obj_scopes} using the scope parameter.")
            else:
                raise ValueError(
                    f"No coordination scopes were found for the coordination type '{coordination_type}'.")

    def get_cell_selection(self, scope=None):
        return self._get_coordination_value('cellSelection', scope)

    def close(self):
        self.config.stop_server(self.port)
        super().close()

    # @anywidget.experimental.command
    def _zarr_get(self, params, buffers):
        [store_url, key] = params
        store = SyncStoreWrapper(self._stores[store_url])
        try:
            result = store.get(key.lstrip("/"), prototype=default_buffer_prototype())
            if result is None:
                buffers = []
            else:
                buffers = [result.to_bytes()]
        except KeyError:
            buffers = []
        # TODO: catch other types of errors here?
        return {"success": len(buffers) == 1}, buffers

    # @anywidget.experimental.command
    def _zarr_get_range(self, params, buffers):
        [store_url, key, range_query] = params
        store = SyncStoreWrapper(self._stores[store_url])
        try:
            range_param = None
            # Reference: https://github.com/manzt/zarrita.js/blob/f63a2521e2b46b22aa26af4146822e4d827dff83/packages/%40zarrita-storage/src/types.ts#L3
            if "suffixLength" in range_query:
                suffix_length = range_query["suffixLength"]
                range_param = SuffixByteRequest(suffix=suffix_length)
            elif "offset" in range_query and "length" in range_query:
                offset = range_query["offset"]
                length = range_query["length"]
                range_param = RangeByteRequest(start=offset, end=(offset + length))
            else:
                raise ValueError(f"Invalid range query: {range_query}. Must contain either 'suffixLength' or both 'offset' and 'length'.")

            result = store.get(key, byte_range=range_param, prototype=default_buffer_prototype())
            if result is None:
                buffers = []
            else:
                buffers = [result.to_bytes()]
        except KeyError:
            buffers = []
        # TODO: catch other types of errors here?
        return {"success": len(buffers) == 1}, buffers

    # @anywidget.experimental.command
    def _zarr_get_multi(self, params_arr, buffers):
        # This variant of _zarr_get and _zarr_get_range supports batching.
        result_dicts = []
        result_buffers = []
        for params in params_arr:
            result_dict, result_buffer_arr = {}, []
            if len(params) == 2:
                result_dict, result_buffer_arr = self._zarr_get(params, buffers)
            elif len(params) == 3:
                result_dict, result_buffer_arr = self._zarr_get_range(params, buffers)
            else:
                raise ValueError("Expected params to have len 2 or 3 in _zarr_get_multi")
            if result_dict["success"] and len(result_buffer_arr) == 1:
                result_dicts.append(result_dict)
                result_buffers.append(result_buffer_arr[0])
            else:
                result_dicts.append({"success": False})
                result_buffers.append(b'')
        return result_dicts, result_buffers

    # @anywidget.experimental.command
    def _plugin_command(self, params, buffers):
        [command_name, command_params] = params
        command_func = self._plugin_commands[command_name]
        return command_func(command_params, buffers)

    def _handle_msg(self, msg: dict) -> None:
        content = msg.get("content", {}).get("data", {}).get("content", {})
        buffers = msg.get("buffers", [])
        if content.get("kind") != "anywidget-command":
            super()._handle_msg(msg)
            return
        self._dispatch_command(content, buffers)

    def _dispatch_command(self, msg: dict, buffers: list[bytes]) -> None:
        name = msg.get("name")
        params = msg.get("msg")
        msg_id = msg.get("id")
        try:
            if name == "_zarr_get":
                response, result_buffers = self._zarr_get(params, buffers)
            elif name == "_zarr_get_range":
                response, result_buffers = self._zarr_get_range(params, buffers)
            elif name == "_zarr_get_multi":
                response, result_buffers = self._zarr_get_multi(params, buffers)
            elif name == "_plugin_command":
                response, result_buffers = self._plugin_command(params, buffers)
            else:
                return
        except Exception as exc:  # noqa: BLE001
            self.send(
                {"id": msg_id, "kind": "anywidget-command-response", "response": {"error": repr(exc)}},
                [],
            )
            return
        self.send(
            {"id": msg_id, "kind": "anywidget-command-response", "response": response},
            result_buffers,
        )

# Launch Vitessce using plain HTML representation (no ipywidgets)


def ipython_display(config, height=600, theme='auto', base_url=None, host_name=None, uid=None, port=None, proxy=False, js_package_version=DEFAULT_JS_PACKAGE_VERSION, js_dev_mode=False, custom_js_url='', plugins=None, remount_on_uid_change=True, page_mode=False, page_esm=None, server_host=None):
    from IPython.display import display, HTML
    uid_str = "vitessce" + get_uid_str(uid)

    base_url, use_port, _ = get_base_url_and_port(
        port, DEFAULT_PORT, proxy=proxy, base_url=base_url, host_name=host_name)
    config_dict = config.to_dict(base_url=base_url)
    routes = config.get_routes()
    serve_routes(config, routes, use_port, server_host)

    plugins = plugins or []
    plugin_esm = [p.plugin_esm for p in plugins]

    model_vals = {
        "uid": uid_str,
        "js_package_version": js_package_version,
        "js_dev_mode": js_dev_mode,
        "custom_js_url": custom_js_url,
        "plugin_esm": plugin_esm,
        "page_mode": page_mode,
        "page_esm": ('' if page_esm is None else page_esm),
        "remount_on_uid_change": remount_on_uid_change,
        "invoke_timeout": 30000,
        "invoke_batched": False,
        "proxy": proxy,
        "has_host_name": host_name is not None,
        "height": height,
        "theme": theme,
        "_config": config_dict,
        "store_urls": [],
    }

    # We need to clean up the React and DOM state in any case in which
    # .display() is being run in the same cell as a previous .display().
    # Otherwise, React tries to diff the virtual DOM,
    # causing the browser to become unresponsive.

    # In the .widget() case, we return a cleanup function that anywidget runs for us.
    # However, in the .display() case, we need to run do cleanup ourselves.
    # However, using IPython.display, there is not bidirectional communication,
    # so we cannot simply sent "events" or "messages" to previously rendered widgets
    # to tell them to clean up. Instead, we need to store a reference to the wrapper
    # div element on the window, scoped to the cell, for cleanup.

    # There are two edge cases in which the user runs .display(), then .widget()
    # or vice-versa, in the same cell -- we do not currently handle those,
    # as this would require using the hack-y cleanup over the AnyWidget cleanup
    # in all cases.

    CLEANUP_STR = """
        // Initialize the global Map if not yet defined.
        if (!window.__VITESSCE_DISPLAY_CELLS__) {
            window.__VITESSCE_DISPLAY_CELLS__ = new Map();
        }

        // Rename for readability.
        const CELL_MAP = window.__VITESSCE_DISPLAY_CELLS__;

        // Need cases for getting parent in plain notebook, colab, etc.
        const potentialParents = [
            nextWidgetEl.closest('.jp-Notebook-cell'), // JupyterLab
            nextWidgetEl.closest('.cell'), // JupyterLab Classic Notebook
        ];

        // Get the cell's parent element.
        const parentEl = potentialParents.find(potentialEl => potentialEl !== null);

        if (parentEl) {
            const prevCleanupFunctionPromise = CELL_MAP.get(parentEl);

            if (prevCleanupFunctionPromise) {
                const prevCleanupFunction = await prevCleanupFunctionPromise;
                prevCleanupFunction();
                CELL_MAP.set(parentEl, null);
            }
        }
    """

    HTML_STR = f"""
        <div id="{uid_str}"></div>

        <script type="module">

            const nextWidgetEl = document.getElementById("{uid_str}");

            """ + ESM + """

            """ + CLEANUP_STR + """

            const nextCleanupFunction = render({
                model: {
                    get: (key) => {
                        const vals = """ + json.dumps(model_vals) + """;
                        return vals[key];
                    },
                    set: () => {},
                    save_changes: () => {},
                    on: () => {},
                },
                el: nextWidgetEl,
                _isFromDisplay: true,
            });

            // Store a reference to the widget div element on the window, scoped to the cell,
            // for future cleanups to use.
            if (parentEl) {
                CELL_MAP.set(parentEl, nextCleanupFunction);
            }
        </script>
    """

    display(HTML(HTML_STR))
