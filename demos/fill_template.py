# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "jinja2",
# ]
# ///
import os
from os.path import join
from jinja2 import Environment, FileSystemLoader
import argparse


def render_json(dir_name, version_str, url_type, port):
    template_dir = join(os.path.dirname(os.path.abspath(__file__)), dir_name)
    env = Environment(loader=FileSystemLoader(template_dir))

    template = env.get_template('vitessce.template.json')

    BASE_URL = {
        'local': f'http://localhost:{port}/{dir_name}/data/processed',
        # Files are uploaded to the S3 bucket vitessce-data-v2,
        # which is served via a CloudFront distribution at data-2.vitessce.io.
        'remote': f'https://data-2.vitessce.io/vitessce-python-demos/{version_str}/{dir_name}'
    }

    out = template.render(
        base_url=BASE_URL[url_type],
    )
    print(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        '-d',
        '--dir_name',
        type=str,
        required=True,
        help='The demo subdirectory'
    )
    parser.add_argument(
        '-t',
        '--url_type',
        type=str,
        required=True,
        help='The URL type, either local or remote'
    )
    parser.add_argument(
        '-v',
        '--version',
        type=str,
        required=False,
        help='The version'
    )
    parser.add_argument(
        '-p',
        '--port',
        type=str,
        default='8000',
        required=False,
        help='The port to use for local URLs'
    )
    args = parser.parse_args()
    if args.url_type == 'remote' and args.version is None:
        raise ValueError('The --version argument must be provided when --url_type == "remote"')
    render_json(
        args.dir_name,
        args.version,
        args.url_type,
        args.port
    )
